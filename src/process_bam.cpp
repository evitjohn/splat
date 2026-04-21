#include <htslib/sam.h>
#include <algorithm>
#include <cmath>
#include "process_bam.h"


bool is_valid_read(bam1_t* b, int min_mapq, int max_isize) {
    bam1_core_t core = b->core;

    if (core.flag & BAM_FUNMAP)          return false;
    if (core.qual < min_mapq)            return false;
    if (core.flag & BAM_FDUP)            return false;
    if (!(core.flag & BAM_FREAD1))       return false;
    if (core.flag & BAM_FSECONDARY)      return false;
    if (core.flag & BAM_FSUPPLEMENTARY)  return false;
    if (core.tid != core.mtid)           return false;
    if (std::abs(core.isize) > max_isize) return false;

    return true;
}


// Replaces compute_mean_length.
//
// Returns:
//   mean_fragment_length = E[t]        = mean trimmed fragment length
//   t_eff                = E[t²] / E[t] = effective t for the SPLAT overlap model
//
// Derivation of t_eff:
//   The SPLAT model assumes all fragments have the same length t, giving
//   overlap probability P ≈ 2t/D. With variable fragment lengths, the
//   expected overlap probability for a random pair (i, j) is:
//       E[P(overlap)] = E[(t_i + t_j) / (2D)] = E[t] / D
//   However, the overlap count is a sum over all fragment PAIRS, and longer
//   fragments contribute to more pairs. The overlap-count-weighted effective t
//   is E[t²] / E[t], which accounts for the fact that a fragment of length t
//   participates in overlaps proportional to t.
//
// When fragment lengths are constant: E[t²]/E[t] = E[t].
// When right-skewed (typical DLP+): E[t²]/E[t] > E[t].
FragStats compute_frag_stats(const std::vector<Insert>& frags) {
    if (frags.empty()) return {0.0, 0.0};

    double sum    = 0.0;
    double sum_sq = 0.0;

    for (const auto& frag : frags) {
        double len = static_cast<double>(frag.end - frag.start);
        sum    += len;
        sum_sq += len * len;
    }

    double n                  = static_cast<double>(frags.size());
    double mean_fragment_length = sum / n;
    double mean_sq            = sum_sq / n;

    // t_eff = E[t²] / E[t]. Guard against zero mean (empty bin guard above
    // handles empty case, but mean_fragment_length could be 0 if all fragments
    // have zero length after trimming — shouldn't happen given MIN_FRAGMENT_LENGTH).
    double t_eff = (mean_fragment_length > 0.0)
                       ? mean_sq / mean_fragment_length
                       : 0.0;

    return {mean_fragment_length, t_eff};
}


std::pair<int,int> compute_insert_stats(const std::vector<Insert>& frags) {
    if (frags.empty()) return {0, 0};

    std::vector<Event> events;
    events.reserve(frags.size() * 2);
    for (const auto& frag : frags) {
        events.push_back({frag.start, true});
        events.push_back({frag.end,   false});
    }

    std::sort(events.begin(), events.end(), [](const Event& a, const Event& b) {
        if (a.pos == b.pos)
            return a.is_start > b.is_start;
        return a.pos < b.pos;
    });

    int max_overlap   = 0;
    int active        = 0;
    int overlap_count = 0;

    for (const Event& e : events) {
        if (e.is_start) {
            overlap_count += active;
            active++;
            if (active > max_overlap) max_overlap = active;
        } else {
            active--;
        }
    }

    return {overlap_count, max_overlap};
}


ChromResult get_stats(std::string& chrom,
                      samFile* fp,
                      sam_hdr_t* hdr,
                      hts_idx_t* idx,
                      int binsize,
                      int mapq,
                      int max_isize,
                      int tn5_trim)
{
    int chrlen = 0;
    for (int i = 0; i < hdr->n_targets; i++) {
        if (std::string(hdr->target_name[i]) == chrom) {
            chrlen = hdr->target_len[i];
            break;
        }
    }
    if (chrlen == 0) {
        return {{}, {}, {}, {}, {}, 0};
    }

    int nbins = (chrlen + binsize - 1) / binsize;

    std::vector<int> bin_counts(nbins, 0);
    std::vector<std::vector<Insert>> Fragments(nbins);

    const int MIN_FRAGMENT_LENGTH = 50;

    hts_itr_t* iter = sam_itr_querys(idx, hdr, chrom.c_str());
    if (!iter) {
        std::vector<double> zero_d(nbins, NAN);
        return {bin_counts, std::vector<int>(nbins, 0),
                std::vector<int>(nbins, 0), zero_d, zero_d, chrlen};
    }

    bam1_t* b = bam_init1();

    while (sam_itr_next(fp, iter, b) >= 0) {
        if (!is_valid_read(b, mapq, max_isize)) continue;

        bam1_core_t core = b->core;

        int raw_start = std::min(core.pos, core.pos + core.isize);
        int raw_end   = std::max(core.pos, core.pos + core.isize);

        int trimmed_start = raw_start + tn5_trim;
        int trimmed_end   = raw_end   - tn5_trim;

        if (trimmed_end - trimmed_start < MIN_FRAGMENT_LENGTH) continue;

        int bin_id = trimmed_start / binsize;
        if (bin_id >= 0 && bin_id < nbins) {
            bin_counts[bin_id]++;
            Fragments[bin_id].push_back({trimmed_start, trimmed_end});
        }
    }

    bam_destroy1(b);
    hts_itr_destroy(iter);

    std::vector<int>    overlap_counts(nbins, 0);
    std::vector<int>    max_overlaps(nbins, 0);
    std::vector<double> mean_frag_vec(nbins, 0.0);  // E[t]        per bin
    std::vector<double> t_eff_vec(nbins, 0.0);       // E[t²]/E[t]  per bin

    for (int i = 0; i < nbins; i++) {
        if (Fragments[i].empty()) {
            mean_frag_vec[i] = NAN;
            t_eff_vec[i]     = NAN;
            continue;
        }
        auto ins_stats        = compute_insert_stats(Fragments[i]);
        overlap_counts[i]     = ins_stats.first;
        max_overlaps[i]       = ins_stats.second;

        auto frag_stats       = compute_frag_stats(Fragments[i]);
        mean_frag_vec[i]      = frag_stats.mean_fragment_length;
        t_eff_vec[i]          = frag_stats.t_eff;
    }

    return {bin_counts, overlap_counts, max_overlaps,
            mean_frag_vec, t_eff_vec, chrlen};
}
