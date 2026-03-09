#include <htslib/sam.h>
#include <algorithm>
#include <cmath>
#include <Rcpp.h>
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


double compute_mean_length(const std::vector<Insert>& frags) {
    if (frags.empty()) return 0.0;
    long total = 0;
    for (const auto& frag : frags) {
        total += (frag.end - frag.start);
    }
    return static_cast<double>(total) / frags.size();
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
    // Find chromosome length in header
    int chrlen = 0;
    for (int i = 0; i < hdr->n_targets; i++) {
        if (std::string(hdr->target_name[i]) == chrom) {
            chrlen = hdr->target_len[i];
            break;
        }
    }
    if (chrlen == 0) {
        // Chromosome not found — return empty
        return {{}, {}, {}, {}, 0};
    }

    int nbins = (chrlen + binsize - 1) / binsize;

    std::vector<int> bin_counts(nbins, 0);
    std::vector<std::vector<Insert>> Fragments(nbins);

    const int MIN_FRAGMENT_LENGTH = 50;

    hts_itr_t* iter = sam_itr_querys(idx, hdr, chrom.c_str());
    if (!iter) {
        // Region not in index — return zeros
        std::vector<double> zero_d(nbins, NAN);
        return {bin_counts, std::vector<int>(nbins, 0),
                std::vector<int>(nbins, 0), zero_d, chrlen};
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

    // Compute overlap stats per bin
    std::vector<int> overlap_counts(nbins, 0);
    std::vector<int> max_overlaps(nbins, 0);
    std::vector<double> t_vec(nbins, 0.0);

    for (int i = 0; i < nbins; i++) {
        if (Fragments[i].empty()) {
            t_vec[i] = NAN;
            continue;
        }
        auto stats       = compute_insert_stats(Fragments[i]);
        overlap_counts[i] = stats.first;
        max_overlaps[i]   = stats.second;
        t_vec[i]          = compute_mean_length(Fragments[i]);
    }

    return {bin_counts, overlap_counts, max_overlaps, t_vec, chrlen};
}
