#include <htslib/sam.h>
#include <algorithm>
#include <cmath>
#include <numeric>   // std::iota
#include "process_bam.h"


// ---------------------------------------------------------------------------
// is_valid_read
// ---------------------------------------------------------------------------
bool is_valid_read(bam1_t* b, int min_mapq, int max_isize) {
    const bam1_core_t& core = b->core;

    if (core.flag & BAM_FUNMAP)          return false;
    if (core.qual < min_mapq)            return false;
    if (core.flag & BAM_FDUP)            return false;
    if (!(core.flag & BAM_FREAD1))       return false;  // process read1 only
    if (core.flag & BAM_FSECONDARY)      return false;
    if (core.flag & BAM_FSUPPLEMENTARY)  return false;
    if (core.tid != core.mtid)           return false;  // inter-chromosomal
    if (std::abs(core.isize) > max_isize) return false;

    return true;
}


// ---------------------------------------------------------------------------
// compute_frag_stats
//
// Returns E[t] and E[t²]/E[t] over the supplied fragment vector.
// Both statistics are computed on INSERT coordinates as stored in frags
// (i.e., post-tn5_trim lengths).
//
// Derivation of t_eff = E[t²]/E[t]:
//   The SPLAT overlap model assumes constant t, giving P(overlap) ≈ 2t/D.
//   With variable lengths, the expected overlap count for a random pair
//   (i, j) from the same bin is proportional to t_i + t_j. Summing over
//   all pairs, longer fragments contribute to more pairs, so the
//   overlap-count-weighted effective t is E[t²]/E[t].
// ---------------------------------------------------------------------------
FragStats compute_frag_stats(const std::vector<Insert>& frags) {
    if (frags.empty()) return {0.0, 0.0};

    double sum    = 0.0;
    double sum_sq = 0.0;

    for (const auto& f : frags) {
        double len  = static_cast<double>(f.end - f.start);
        sum        += len;
        sum_sq     += len * len;
    }

    double n                    = static_cast<double>(frags.size());
    double mean_fragment_length = sum / n;
    double mean_sq              = sum_sq / n;
    double t_eff                = (mean_fragment_length > 0.0)
                                      ? mean_sq / mean_fragment_length
                                      : 0.0;

    return {mean_fragment_length, t_eff};
}


// ---------------------------------------------------------------------------
// compute_insert_stats
//
// Sweep-line algorithm: counts pairwise overlapping fragment pairs and
// the maximum simultaneous depth within a bin.
//
// Complexity: O(n log n) in the number of fragments.
// ---------------------------------------------------------------------------
std::pair<int, int> compute_insert_stats(const std::vector<Insert>& frags) {
    if (frags.empty()) return {0, 0};

    std::vector<Event> events;
    events.reserve(frags.size() * 2);
    for (const auto& f : frags) {
        events.push_back({f.start, true});
        events.push_back({f.end,   false});
    }

    std::sort(events.begin(), events.end(), [](const Event& a, const Event& b) {
        if (a.pos == b.pos) return a.is_start > b.is_start;  // starts before ends
        return a.pos < b.pos;
    });

    int max_depth     = 0;
    int active        = 0;
    int overlap_count = 0;

    for (const Event& e : events) {
        if (e.is_start) {
            overlap_count += active;   // overlaps with all currently open fragments
            active++;
            if (active > max_depth) max_depth = active;
        } else {
            active--;
        }
    }

    return {overlap_count, max_depth};
}


// ---------------------------------------------------------------------------
// filter_shadow_fragments
//
// Shadow fragments are defined as fragments that share a start OR end
// coordinate with a longer fragment of the same strand orientation.
// They arise from chimeric ligation products and read-through Tn5 events
// where one insertion site is shared with a genuine fragment.
//
// Removing them before overlap counting prevents one category of spurious
// overlaps (shadow always overlaps its parent by construction) from
// inflating h_obs and therefore γ.
//
// Algorithm:
//   1. Sort by (strand, start, length DESC): mark shorter duplicates as shadows
//   2. Sort by (strand, end,   length DESC): mark shorter duplicates as shadows
//   3. Return non-shadow fragments and count removed.
//
// A fragment that shares both a start and an end with longer fragments is
// marked exactly once (is_shadow is boolean, not a counter).
//
// Complexity: O(n log n).
// ---------------------------------------------------------------------------
std::pair<std::vector<Insert>, int>
filter_shadow_fragments(const std::vector<Insert>& frags) {
    int n = static_cast<int>(frags.size());
    if (n < 2) return {frags, 0};

    std::vector<bool>   is_shadow(n, false);
    std::vector<size_t> idx(n);
    std::iota(idx.begin(), idx.end(), 0);

    // Helper: fragment length
    auto flen = [&frags](size_t i) {
        return frags[i].end - frags[i].start;
    };

    // ---- start-coordinate shadows ----------------------------------------
    std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) {
        if (frags[a].forward_strand != frags[b].forward_strand)
            return frags[a].forward_strand > frags[b].forward_strand;
        if (frags[a].start != frags[b].start)
            return frags[a].start < frags[b].start;
        return flen(a) > flen(b);   // longest first within group
    });

    for (int k = 1; k < n; k++) {
        const auto& cur  = frags[idx[k]];
        const auto& prev = frags[idx[k - 1]];
        if (cur.start          == prev.start &&
            cur.forward_strand == prev.forward_strand) {
            is_shadow[idx[k]] = true;
        }
    }

    // ---- end-coordinate shadows ------------------------------------------
    std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) {
        if (frags[a].forward_strand != frags[b].forward_strand)
            return frags[a].forward_strand > frags[b].forward_strand;
        if (frags[a].end != frags[b].end)
            return frags[a].end < frags[b].end;
        return flen(a) > flen(b);   // longest first within group
    });

    for (int k = 1; k < n; k++) {
        const auto& cur  = frags[idx[k]];
        const auto& prev = frags[idx[k - 1]];
        if (cur.end            == prev.end &&
            cur.forward_strand == prev.forward_strand) {
            is_shadow[idx[k]] = true;
        }
    }

    // ---- build clean vector ----------------------------------------------
    std::vector<Insert> clean;
    clean.reserve(n);
    int n_removed = 0;

    for (int i = 0; i < n; i++) {
        if (!is_shadow[i]) {
            clean.push_back(frags[i]);
        } else {
            n_removed++;
        }
    }

    return {clean, n_removed};
}


// ---------------------------------------------------------------------------
// get_stats
//
// Per-chromosome entry point. Iterates over BAM reads, assigns trimmed
// fragments to 1-Mb bins, applies the shadow filter, then computes:
//   - shadow-adjusted read counts
//   - pairwise overlap counts (on clean fragments)
//   - fragment-length statistics (on clean fragments)
//   - shadow fragment counts per bin (QC)
//
// Parameters:
//   min_fragment_length  post-trim minimum (bp). Fragments shorter than
//                        this after trimming are discarded before binning.
//   max_fragment_length  post-trim maximum (bp). Fragments longer than
//                        this are likely chimeric ligation products.
// ---------------------------------------------------------------------------
ChromResult get_stats(std::string& chrom,
                      samFile*    fp,
                      sam_hdr_t*  hdr,
                      hts_idx_t*  idx,
                      int binsize,
                      int mapq,
                      int max_isize,
                      int tn5_trim,
                      int min_fragment_length,
                      int max_fragment_length)
{
    // ---- chromosome length -----------------------------------------------
    int chrlen = 0;
    for (int i = 0; i < hdr->n_targets; i++) {
        if (std::string(hdr->target_name[i]) == chrom) {
            chrlen = hdr->target_len[i];
            break;
        }
    }
    if (chrlen == 0) {
        return {{}, {}, {}, {}, {}, {}, 0};
    }

    int nbins = (chrlen + binsize - 1) / binsize;

    // Pre-allocate fragment storage per bin
    // Note: bin_counts is now computed AFTER shadow filtering (see below).
    std::vector<std::vector<Insert>> Fragments(nbins);

    // ---- read BAM -----------------------------------------------------------
    hts_itr_t* iter = sam_itr_querys(idx, hdr, chrom.c_str());
    if (!iter) {
        std::vector<int>    zeros_i(nbins, 0);
        std::vector<double> nans_d(nbins, NAN);
        return {zeros_i, zeros_i, zeros_i, nans_d, nans_d, zeros_i, chrlen};
    }

    bam1_t* b = bam_init1();

    while (sam_itr_next(fp, iter, b) >= 0) {
        if (!is_valid_read(b, mapq, max_isize)) continue;

        const bam1_core_t& core = b->core;

        int raw_start = std::min(core.pos,
                                 static_cast<int>(core.pos) + core.isize);
        int raw_end   = std::max(core.pos,
                                 static_cast<int>(core.pos) + core.isize);

        int trimmed_start = raw_start + tn5_trim;
        int trimmed_end   = raw_end   - tn5_trim;
        int frag_len      = trimmed_end - trimmed_start;

        // Post-trim length filters (both bounds are user-configurable)
        if (frag_len < min_fragment_length) continue;
        if (frag_len > max_fragment_length) continue;

        // Strand of read1: false = reverse (Crick), true = forward (Watson)
        bool fwd = !(core.flag & BAM_FREVERSE);

        int bin_id = trimmed_start / binsize;
        if (bin_id >= 0 && bin_id < nbins) {
            Fragments[bin_id].push_back({trimmed_start, trimmed_end, fwd});
        }
    }

    bam_destroy1(b);
    hts_itr_destroy(iter);

    // ---- per-bin processing ------------------------------------------------
    // bin_counts is set to the shadow-filtered fragment count so that reads
    // and overlaps are on the same (clean) fragment population.
    std::vector<int>    bin_counts(nbins, 0);
    std::vector<int>    overlap_counts(nbins, 0);
    std::vector<int>    max_overlaps(nbins, 0);
    std::vector<double> mean_frag_vec(nbins, NAN);
    std::vector<double> t_eff_vec(nbins, NAN);
    std::vector<int>    shadow_counts(nbins, 0);  // QC: fragments removed per bin

    for (int i = 0; i < nbins; i++) {
        if (Fragments[i].empty()) continue;

        // Shadow filter — must come before any counting
        auto [clean_frags, n_removed] = filter_shadow_fragments(Fragments[i]);
        shadow_counts[i] = n_removed;

        if (clean_frags.empty()) continue;

        // Read count = number of CLEAN fragments (shadow-adjusted)
        bin_counts[i] = static_cast<int>(clean_frags.size());

        // Overlap and depth statistics on clean fragments
        auto [nov, max_ov]  = compute_insert_stats(clean_frags);
        overlap_counts[i]   = nov;
        max_overlaps[i]     = max_ov;

        // Fragment-length statistics on clean fragments
        auto fs          = compute_frag_stats(clean_frags);
        mean_frag_vec[i] = fs.mean_fragment_length;
        t_eff_vec[i]     = fs.t_eff;
    }

    return {bin_counts, overlap_counts, max_overlaps,
            mean_frag_vec, t_eff_vec, shadow_counts, chrlen};
}
