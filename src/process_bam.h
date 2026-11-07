#ifndef PROCESS_BAM_H
#define PROCESS_BAM_H

#include <vector>
#include <string>
#include <tuple>
#include <utility>
#include <htslib/sam.h>

// ---------------------------------------------------------------------------
// Insert: one trimmed fragment (template span, not read span).
// forward_strand = true  -> read1 aligned to forward (Watson) strand.
// ---------------------------------------------------------------------------
struct Insert {
    int  start;
    int  end;
    bool forward_strand;
};

struct Event {
    int  pos;
    bool is_start;
    bool from_b;      // used only by the cross-cell sweep; false for within-cell
};

// Per-bin fragment-length statistics. mean_fragment_length = E[t] is the model t;
// t_eff = E[t^2]/E[t] is QC only (see the original header for the derivation).
struct FragStats {
    double mean_fragment_length;
    double t_eff;
};

// ---------------------------------------------------------------------------
// Fragment-filter settings, in one place (new). Field order documents the
// order in which the filters are applied in collect_fragments().
//
//   mapq                 read-1 MAPQ >= mapq  (as before)
//   mate_mapq            if >= 0: the MATE's MAPQ must also be >= mate_mapq.
//                        Found by pairing records by QNAME inside a sliding
//                        window of max_isize + pair_window bp on the
//                        coordinate-sorted BAM (no name sort, no MQ tag
//                        needed). -1 = off.
//   max_isize            |TLEN| <= max_isize (pre-trim)
//   tn5_trim             bp trimmed from each fragment end
//   min/max_fragment_length   post-trim length window
//   near_dup_window      w (bp) for the near-duplicate test |dstart|<=w, |dend|<=w
//   near_dup_filter      drop the shorter member of each same-strand
//                        near-duplicate pair (counts are taken before removal)
// ---------------------------------------------------------------------------
struct FragFilter {
    int  mapq                = 30;
    int  mate_mapq           = -1;
    int  pair_window         = 1000;
    int  max_isize           = 600;
    int  tn5_trim            = 10;
    int  min_fragment_length = 50;
    int  max_fragment_length = 600;
    int  near_dup_window     = 2;
    bool near_dup_filter     = false;
};

// Per-chromosome fragment-level counters filled by collect_fragments().
struct CollectCounts {
    std::vector<int> shadow;          // fragments removed by the shadow filter, per bin
    std::vector<int> near_dup_same;   // same-strand near-duplicate pairs, per bin (before any removal)
    std::vector<int> near_dup_opp;    // opposite-strand pairs meeting the same test (chance baseline)
    std::vector<int> near_dup_removed;// fragments removed by near_dup_filter, per bin
    int mate_low_mapq = 0;            // read-1 records dropped because the mate's MAPQ < mate_mapq
    int mate_missing  = 0;            // read-1 records dropped because no primary mate record was found in the window
    int n_candidates  = 0;            // read-1 records that passed every other filter (denominator)
};

// ---------------------------------------------------------------------------
// ChromResult: per-chromosome output of get_stats(). Indices 0-6 UNCHANGED;
// 7-11 appended.
//   0  read_counts   1 overlaps   2 max_overlaps   3 mean_fragment_length
//   4  t_eff         5 shadow_counts   6 chrlen
//   7  near_dup_same   8 near_dup_opp   9 near_dup_removed   (per bin)
//  10  mate counters: {mate_low_mapq, mate_missing, n_candidates}
// ---------------------------------------------------------------------------
using ChromResult = std::tuple<
    std::vector<int>, std::vector<int>, std::vector<int>,
    std::vector<double>, std::vector<double>,
    std::vector<int>, int,
    std::vector<int>, std::vector<int>, std::vector<int>,
    std::vector<int>
>;

// CrossResult (pairwise, unchanged): cross_overlaps, n_a, n_b, mean_frag_len, chrlen
using CrossResult = std::tuple<std::vector<int>, std::vector<int>, std::vector<int>, std::vector<double>, int>;

// PooledCrossResult (new): all cells of a library at once, per bin.
//   0 cross_overlaps = overlaps among the pooled fragments minus the within-cell overlaps
//   1 sum_n          = total fragments
//   2 sum_n2         = sum over cells of n_cell^2   (so pairs across cells = (sum_n^2 - sum_n2)/2)
//   3 mean_t         = E[t] over the pooled fragments
//   4 chrlen
// Independent-placement expectation of (0):  mean_t * (sum_n^2 - sum_n2) / binsize.
using PooledCrossResult = std::tuple<std::vector<double>, std::vector<int>, std::vector<double>, std::vector<double>, int>;

struct NearDupResult { int n_same; int n_opp; std::vector<Insert> kept; };

bool is_valid_read(bam1_t* b, int min_mapq, int max_isize);
bool fragment_span(const bam1_core_t& core, int& raw_start, int& raw_end);
FragStats compute_frag_stats(const std::vector<Insert>& frags);
std::pair<int, int> compute_insert_stats(const std::vector<Insert>& frags);
int compute_cross_overlaps(const std::vector<Insert>& a, const std::vector<Insert>& b);
std::pair<std::vector<Insert>, int> filter_shadow_fragments(const std::vector<Insert>& frags);
NearDupResult count_near_duplicates(const std::vector<Insert>& frags, int w, bool remove, bool exclude_exact = true);

std::vector<std::vector<Insert>>
collect_fragments(std::string& chrom, samFile* fp, sam_hdr_t* hdr, hts_idx_t* idx,
                  int binsize, const FragFilter& ff, int& chrlen, CollectCounts* counts = nullptr);

ChromResult get_stats(std::string& chrom, samFile* fp, sam_hdr_t* hdr, hts_idx_t* idx,
                      int binsize, const FragFilter& ff);

CrossResult get_cross_stats(std::string& chrom,
                            samFile* fp_a, sam_hdr_t* hdr_a, hts_idx_t* idx_a,
                            samFile* fp_b, sam_hdr_t* hdr_b, hts_idx_t* idx_b,
                            int binsize, const FragFilter& ff);

PooledCrossResult get_pooled_cross_stats(std::string& chrom, const std::vector<std::string>& bam_files,
                                         int binsize, const FragFilter& ff);

#endif // PROCESS_BAM_H
