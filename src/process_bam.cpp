#include <htslib/sam.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <numeric>   // std::iota
#include "process_bam.h"


// ---------------------------------------------------------------------------
// is_valid_read
//
// read1 only, so each template contributes exactly one fragment.
//
// CHANGED: added BAM_FPAIRED / BAM_FMUNMAP / BAM_FPROPER_PAIR checks and a
// non-zero isize requirement. Without them, records whose mate is unmapped or
// improperly paired reach fragment_span(), where core.mpos is unreliable.
// ---------------------------------------------------------------------------
bool is_valid_read(bam1_t* b, int min_mapq, int max_isize) {
    const bam1_core_t& core = b->core;

    if (!(core.flag & BAM_FPAIRED))      return false;  // SPLAT requires PE
    if (core.flag & BAM_FUNMAP)          return false;
    if (core.flag & BAM_FMUNMAP)         return false;  // mate unmapped
    if (!(core.flag & BAM_FPROPER_PAIR)) return false;
    if (core.qual < min_mapq)            return false;
    if (core.flag & BAM_FDUP)            return false;
    if (core.flag & BAM_FQCFAIL)         return false;
    if (!(core.flag & BAM_FREAD1))       return false;  // process read1 only
    if (core.flag & BAM_FSECONDARY)      return false;
    if (core.flag & BAM_FSUPPLEMENTARY)  return false;
    if (core.tid != core.mtid)           return false;  // inter-chromosomal
    if (core.mpos < 0)                   return false;
    if (core.isize == 0)                 return false;
    if (std::abs(core.isize) > max_isize) return false;

    return true;
}


// ---------------------------------------------------------------------------
// fragment_span
//
// BUG FIX. The previous implementation was
//
//     raw_start = min(core.pos, core.pos + core.isize);
//     raw_end   = max(core.pos, core.pos + core.isize);
//
// core.isize (TLEN) is SIGNED: positive on the leftmost segment of the pair,
// negative on the rightmost. The identity  pos + isize == fragment end  holds
// ONLY when this read is the leftmost mate. Because is_valid_read() selects
// read1, and read1 is the leftmost mate only ~50% of the time, half of all
// fragments were reconstructed wrongly.
//
// For read1 on the reverse strand, with fragment [F, F+M) and read1 aligned
// length R1:
//     core.pos      = F + M - R1
//     core.isize    = -M
//     pos + isize   = F - R1
// giving the interval [F - R1, F + M - R1]: the LENGTH is correct (M) but the
// POSITION is shifted upstream by one read length (151 bp in DLP+ 2x151).
//
// Because the length is right, this is invisible in every fragment-length QC
// plot, in read counts and in bin assignment. It is visible only in overlaps,
// where a fragment displaced by ~0.6 of its own length lands on top of its
// own-copy tiling neighbour and manufactures same-copy overlaps. Measured on
// HCT116 diploid G1 chrX (a haploid chromosome, where the true overlap count
// is zero) this alone accounted for roughly a third of the observed overlaps.
//
// Correct reconstruction: leftmost of the two mate positions, plus |TLEN|.
// ---------------------------------------------------------------------------
bool fragment_span(const bam1_core_t& core, int& raw_start, int& raw_end) {
    int mate_pos = static_cast<int>(core.mpos);
    int self_pos = static_cast<int>(core.pos);

    raw_start = std::min(self_pos, mate_pos);
    raw_end   = raw_start + std::abs(core.isize);

    if (raw_start < 0)        return false;
    if (raw_end <= raw_start) return false;
    return true;
}


// ---------------------------------------------------------------------------
// compute_frag_stats
//
// Returns E[t] and E[t^2]/E[t] over the supplied fragments, on post-trim
// lengths.
//
// CHANGED: the model statistic is now mean_fragment_length = E[t].
// t_eff = E[t^2]/E[t] is retained for QC only. See the derivation in
// process_bam.h. The previous comment claimed "longer fragments contribute to
// more pairs" -- they do not; every fragment is in exactly (n-1) pairs.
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
// Sweep line: pairwise overlapping fragment pairs and max simultaneous depth.
// Unchanged except for the extra Event field. Starts are processed before ends
// at equal coordinates, so abutting fragments (end_i == start_j) do NOT count
// as overlapping. That matters: Tn5 leaves a 9 bp gap-fill duplication, so
// adjacent tiles overlap by 9 bp in reference coordinates. tn5_trim >= 10
// separates them. At tn5_trim = 0 the measured exclusion on haploid chrX
// collapses from ~0.48 to ~0.07, i.e. the trim is load-bearing.
// ---------------------------------------------------------------------------
std::pair<int, int> compute_insert_stats(const std::vector<Insert>& frags) {
    if (frags.empty()) return {0, 0};

    std::vector<Event> events;
    events.reserve(frags.size() * 2);
    for (const auto& f : frags) {
        events.push_back({f.start, true,  false});
        events.push_back({f.end,   false, false});
    }

    std::sort(events.begin(), events.end(), [](const Event& a, const Event& b) {
        if (a.pos == b.pos) return a.is_start < b.is_start;  // ends before starts
        return a.pos < b.pos;
    });

    int max_depth     = 0;
    int active        = 0;
    int overlap_count = 0;

    for (const Event& e : events) {
        if (e.is_start) {
            overlap_count += active;
            active++;
            if (active > max_depth) max_depth = active;
        } else {
            active--;
        }
    }

    return {overlap_count, max_depth};
}


// ---------------------------------------------------------------------------
// compute_cross_overlaps
//
// NEW. Counts overlapping pairs with one fragment from a and one from b,
// using a two-counter sweep line. Same tie-breaking as compute_insert_stats.
// ---------------------------------------------------------------------------
int compute_cross_overlaps(const std::vector<Insert>& a,
                           const std::vector<Insert>& b) {
    if (a.empty() || b.empty()) return 0;

    std::vector<Event> events;
    events.reserve((a.size() + b.size()) * 2);
    for (const auto& f : a) {
        events.push_back({f.start, true,  false});
        events.push_back({f.end,   false, false});
    }
    for (const auto& f : b) {
        events.push_back({f.start, true,  true});
        events.push_back({f.end,   false, true});
    }

    std::sort(events.begin(), events.end(), [](const Event& x, const Event& y) {
        if (x.pos == y.pos) return x.is_start < y.is_start;  // ends before starts
        return x.pos < y.pos;
    });

    int active_a = 0, active_b = 0;
    long long cross = 0;

    for (const Event& e : events) {
        if (e.is_start) {
            if (e.from_b) { cross += active_a; active_b++; }
            else          { cross += active_b; active_a++; }
        } else {
            if (e.from_b) active_b--; else active_a--;
        }
    }

    return static_cast<int>(cross);
}


// ---------------------------------------------------------------------------
// filter_shadow_fragments
//
// Unchanged. Removes fragments sharing a start OR end coordinate with a longer
// same-strand fragment.
//
// NOTE: on HCT116 DLP+ this is close to inert -- it removes 0.06-0.17% of
// fragments, and post-MarkDuplicates there are zero coordinate-identical
// fragments within a cell. It is kept because it is cheap and harmless, but do
// not rely on it to control the overlap background. The residual background is
// not duplicate-driven (see the alpha term in the R model).
// ---------------------------------------------------------------------------
std::pair<std::vector<Insert>, int>
filter_shadow_fragments(const std::vector<Insert>& frags) {
    int n = static_cast<int>(frags.size());
    if (n < 2) return {frags, 0};

    std::vector<bool>   is_shadow(n, false);
    std::vector<size_t> idx(n);
    std::iota(idx.begin(), idx.end(), 0);

    auto flen = [&frags](size_t i) {
        return frags[i].end - frags[i].start;
    };

    // ---- start-coordinate shadows ----------------------------------------
    std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) {
        if (frags[a].forward_strand != frags[b].forward_strand)
            return frags[a].forward_strand > frags[b].forward_strand;
        if (frags[a].start != frags[b].start)
            return frags[a].start < frags[b].start;
        return flen(a) > flen(b);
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
        return flen(a) > flen(b);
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
        if (!is_shadow[i]) clean.push_back(frags[i]);
        else               n_removed++;
    }

    return {clean, n_removed};
}


// ---------------------------------------------------------------------------
// collect_fragments
//
// NEW (refactor). Shared by get_stats() and get_cross_stats() so both use an
// identical fragment definition. Returns shadow-cleaned fragments per bin.
// chrlen is set to 0 if the chromosome is absent from the header.
// ---------------------------------------------------------------------------
std::vector<std::vector<Insert>>
collect_fragments(std::string& chrom,
                  samFile*    fp,
                  sam_hdr_t*  hdr,
                  hts_idx_t*  idx,
                  int binsize,
                  int mapq,
                  int max_isize,
                  int tn5_trim,
                  int min_fragment_length,
                  int max_fragment_length,
                  int& chrlen,
                  std::vector<int>* shadow_counts)
{
    chrlen = 0;
    for (int i = 0; i < hdr->n_targets; i++) {
        if (std::string(hdr->target_name[i]) == chrom) {
            chrlen = static_cast<int>(hdr->target_len[i]);
            break;
        }
    }
    if (chrlen == 0) return {};

    int nbins = (chrlen + binsize - 1) / binsize;
    std::vector<std::vector<Insert>> Fragments(nbins);
    if (shadow_counts) shadow_counts->assign(nbins, 0);

    hts_itr_t* iter = sam_itr_querys(idx, hdr, chrom.c_str());
    if (!iter) return Fragments;

    bam1_t* b = bam_init1();

    while (sam_itr_next(fp, iter, b) >= 0) {
        if (!is_valid_read(b, mapq, max_isize)) continue;

        const bam1_core_t& core = b->core;

        int raw_start = 0, raw_end = 0;
        if (!fragment_span(core, raw_start, raw_end)) continue;

        int trimmed_start = raw_start + tn5_trim;
        int trimmed_end   = raw_end   - tn5_trim;
        int frag_len      = trimmed_end - trimmed_start;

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

    // Shadow filter, in place, before any counting.
    for (int i = 0; i < nbins; i++) {
        if (Fragments[i].empty()) continue;
        auto res = filter_shadow_fragments(Fragments[i]);
        Fragments[i] = std::move(res.first);
        if (shadow_counts) (*shadow_counts)[i] = res.second;
    }

    return Fragments;
}


// ---------------------------------------------------------------------------
// get_stats
//
// Per-chromosome entry point. Output tuple layout is unchanged, so existing R
// code that consumes it keeps working. What changed is the fragment
// definition (fragment_span) and which statistic the model should read
// (mean_fragment_length, not t_eff).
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
    int chrlen = 0;
    std::vector<int> shadow_counts;

    auto Fragments = collect_fragments(chrom, fp, hdr, idx, binsize, mapq,
                                       max_isize, tn5_trim,
                                       min_fragment_length, max_fragment_length,
                                       chrlen, &shadow_counts);

    if (chrlen == 0) return {{}, {}, {}, {}, {}, {}, 0};

    int nbins = static_cast<int>(Fragments.size());
    if (nbins == 0) {
        nbins = (chrlen + binsize - 1) / binsize;
        std::vector<int>    zeros_i(nbins, 0);
        std::vector<double> nans_d(nbins, NAN);
        return {zeros_i, zeros_i, zeros_i, nans_d, nans_d, zeros_i, chrlen};
    }

    std::vector<int>    bin_counts(nbins, 0);
    std::vector<int>    overlap_counts(nbins, 0);
    std::vector<int>    max_overlaps(nbins, 0);
    std::vector<double> mean_frag_vec(nbins, NAN);
    std::vector<double> t_eff_vec(nbins, NAN);

    if (static_cast<int>(shadow_counts.size()) != nbins)
        shadow_counts.assign(nbins, 0);

    for (int i = 0; i < nbins; i++) {
        const auto& clean_frags = Fragments[i];
        if (clean_frags.empty()) continue;

        bin_counts[i] = static_cast<int>(clean_frags.size());

        auto ov           = compute_insert_stats(clean_frags);
        overlap_counts[i] = ov.first;
        max_overlaps[i]   = ov.second;

        auto fs          = compute_frag_stats(clean_frags);
        mean_frag_vec[i] = fs.mean_fragment_length;
        t_eff_vec[i]     = fs.t_eff;
    }

    return {bin_counts, overlap_counts, max_overlaps,
            mean_frag_vec, t_eff_vec, shadow_counts, chrlen};
}


// ---------------------------------------------------------------------------
// get_cross_stats
//
// NEW. Counts overlapping fragment pairs BETWEEN two cells, per bin.
//
// Two different cells are independent DNA copies with no shared tiling
// constraint, so the normalised cross-cell statistic
//
//   k_cross = sum(cross_overlaps) / sum( 2 * t * n_a * n_b / binsize )
//
// must equal 1. Measured on HCT116 it is 1.02-1.09 across libraries, cell
// lines and chromosomes. Use it to divide the within-cell k, which removes
// residual error in the effective mappable length, GC, and bin-edge
// truncation without having to model any of them -- and works on datasets
// with no ground truth, needing only two or more cells.
// ---------------------------------------------------------------------------
CrossResult get_cross_stats(std::string& chrom,
                            samFile* fp_a, sam_hdr_t* hdr_a, hts_idx_t* idx_a,
                            samFile* fp_b, sam_hdr_t* hdr_b, hts_idx_t* idx_b,
                            int binsize,
                            int mapq,
                            int max_isize,
                            int tn5_trim,
                            int min_fragment_length,
                            int max_fragment_length)
{
    int len_a = 0, len_b = 0;

    auto FA = collect_fragments(chrom, fp_a, hdr_a, idx_a, binsize, mapq,
                                max_isize, tn5_trim, min_fragment_length,
                                max_fragment_length, len_a, nullptr);
    auto FB = collect_fragments(chrom, fp_b, hdr_b, idx_b, binsize, mapq,
                                max_isize, tn5_trim, min_fragment_length,
                                max_fragment_length, len_b, nullptr);

    if (len_a == 0 || len_b == 0 || len_a != len_b) {
        return {{}, {}, {}, {}, 0};
    }

    int nbins = std::min(static_cast<int>(FA.size()),
                         static_cast<int>(FB.size()));

    std::vector<int>    cross(nbins, 0);
    std::vector<int>    n_a(nbins, 0);
    std::vector<int>    n_b(nbins, 0);
    std::vector<double> mean_t(nbins, NAN);

    for (int i = 0; i < nbins; i++) {
        n_a[i] = static_cast<int>(FA[i].size());
        n_b[i] = static_cast<int>(FB[i].size());
        if (n_a[i] == 0 || n_b[i] == 0) continue;

        cross[i] = compute_cross_overlaps(FA[i], FB[i]);

        // E[t] over the pooled fragments: the cross-pair overlap probability
        // is (t_i + t_j)/D, so the pooled arithmetic mean is the right t.
        double sum = 0.0;
        for (const auto& f : FA[i]) sum += (f.end - f.start);
        for (const auto& f : FB[i]) sum += (f.end - f.start);
        mean_t[i] = sum / static_cast<double>(n_a[i] + n_b[i]);
    }

    return {cross, n_a, n_b, mean_t, len_a};
}
