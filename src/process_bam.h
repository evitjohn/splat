#ifndef PROCESS_BAM_H
#define PROCESS_BAM_H

#include <vector>
#include <string>
#include <tuple>
#include <htslib/sam.h>

struct Insert {
    int start;
    int end;
};

struct Event {
    int pos;
    bool is_start;
};

// Per-bin fragment length statistics.
// mean_fragment_length = E[t]       = mean(frag.end - frag.start)
// t_eff                = E[t²]/E[t] = overlap-corrected effective t
//
// E[t²]/E[t] is the correct parameter for the SPLAT overlap model when
// fragment lengths are variable. For fixed-length fragments E[t²]/E[t] = E[t].
// For right-skewed distributions (typical DLP+), E[t²]/E[t] > E[t].
struct FragStats {
    double mean_fragment_length;  // E[t]        — replaces mean_isize
    double t_eff;                 // E[t²] / E[t] — use this in the model
};

// Per-chromosome result: read_counts, overlaps, max_overlaps,
//                        mean_fragment_length, t_eff, chrlen
using ChromResult = std::tuple<
    std::vector<int>,      // read_counts
    std::vector<int>,      // overlaps
    std::vector<int>,      // max_overlaps
    std::vector<double>,   // mean_fragment_length  (was: mean_isize)
    std::vector<double>,   // t_eff                 (new)
    int                    // chrlen
>;

bool is_valid_read(bam1_t* b, int min_mapq, int max_isize);
FragStats compute_frag_stats(const std::vector<Insert>& frags);
std::pair<int,int> compute_insert_stats(const std::vector<Insert>& frags);

ChromResult get_stats(std::string& chrom,
                      samFile* fp,
                      sam_hdr_t* hdr,
                      hts_idx_t* idx,
                      int binsize,
                      int mapq,
                      int max_isize,
                      int tn5_trim);

#endif // PROCESS_BAM_H
