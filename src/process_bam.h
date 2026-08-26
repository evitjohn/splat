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

// ---------------------------------------------------------------------------
// Per-bin fragment-length statistics.
//
//   mean_fragment_length = E[t]        <- USE THIS IN THE SPLAT MODEL
//   t_eff                = E[t^2]/E[t]    QC / diagnostics only
//
// The SPLAT overlap term needs the ARITHMETIC MEAN fragment length.
//
// Two fragments with starts uniform on [0, D) overlap with probability
//   P = (t_i + t_j)/D - t_i t_j / D^2  ~=  (t_i + t_j)/D.
// Every fragment participates in exactly (n-1) pairs regardless of its own
// length, so
//   sum_{i<j} (t_i + t_j) = (n-1) * sum_i t_i,
// i.e. the effective length is E[t], not the size-biased mean E[t^2]/E[t].
//
// E[t^2]/E[t] answers a different question (the expected length of the
// fragment covering a randomly chosen base) and inflates t by (1 + CV^2).
// Measured on HCT116 DLP+ that is a factor of 1.138, which biases c downward
// via  1 - 1/c_hat = (1 - 1/c) / rho,  with zero bias at c = 1 (so a
// single-copy calibration anchor cannot detect it).
// ---------------------------------------------------------------------------
struct FragStats {
    double mean_fragment_length;  // E[t]        -- model t
    double t_eff;                 // E[t^2]/E[t] -- QC only
};

// ---------------------------------------------------------------------------
// ChromResult: per-chromosome output of get_stats(). Layout UNCHANGED.
//
//   0  read_counts          - fragments per bin (shadow-filtered)
//   1  overlaps             - pairwise overlaps per bin (shadow-filtered)
//   2  max_overlaps         - max simultaneous depth per bin
//   3  mean_fragment_length - E[t] per bin   (model t)
//   4  t_eff                - E[t^2]/E[t] per bin (QC only)
//   5  shadow_counts        - fragments removed by shadow filter per bin
//   6  chrlen               - chromosome length in bp
// ---------------------------------------------------------------------------
using ChromResult = std::tuple<
    std::vector<int>,      // 0: read_counts
    std::vector<int>,      // 1: overlaps
    std::vector<int>,      // 2: max_overlaps
    std::vector<double>,   // 3: mean_fragment_length
    std::vector<double>,   // 4: t_eff
    std::vector<int>,      // 5: shadow_counts
    int                    // 6: chrlen
>;

// ---------------------------------------------------------------------------
// CrossResult: per-chromosome output of get_cross_stats().
//
//   0  cross_overlaps - overlapping (A,B) fragment pairs per bin
//   1  n_a            - clean fragments from cell A per bin
//   2  n_b            - clean fragments from cell B per bin
//   3  mean_frag_len  - E[t] over the pooled A+B fragments per bin
//   4  chrlen
//
// The independent-placement baseline is
//   k_cross = sum(cross_overlaps) / sum( 2 * t * n_a * n_b / binsize )
// which equals 1 when fragments are placed independently. Two different
// cells are unambiguously independent DNA copies, so this measures the
// normalisation empirically and absorbs mappable-length, GC and bin-edge
// effects without modelling them. Divide the within-cell k by it.
// ---------------------------------------------------------------------------
using CrossResult = std::tuple<
    std::vector<int>,      // 0: cross_overlaps
    std::vector<int>,      // 1: n_a
    std::vector<int>,      // 2: n_b
    std::vector<double>,   // 3: mean_frag_len
    int                    // 4: chrlen
>;

// ---------------------------------------------------------------------------
// Function declarations
// ---------------------------------------------------------------------------

bool is_valid_read(bam1_t* b, int min_mapq, int max_isize);

// Reconstruct the template span from a read1 record.
// Returns false if the record does not define a usable fragment.
bool fragment_span(const bam1_core_t& core, int& raw_start, int& raw_end);

FragStats compute_frag_stats(const std::vector<Insert>& frags);

std::pair<int, int> compute_insert_stats(const std::vector<Insert>& frags);

// Overlapping pairs with one fragment from a and one from b.
int compute_cross_overlaps(const std::vector<Insert>& a,
                           const std::vector<Insert>& b);

std::pair<std::vector<Insert>, int>
filter_shadow_fragments(const std::vector<Insert>& frags);

// Collect trimmed, filtered, shadow-cleaned fragments into per-bin vectors.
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
                  std::vector<int>* shadow_counts = nullptr);

ChromResult get_stats(std::string& chrom,
                      samFile*    fp,
                      sam_hdr_t*  hdr,
                      hts_idx_t*  idx,
                      int binsize,
                      int mapq,
                      int max_isize,
                      int tn5_trim,
                      int min_fragment_length,
                      int max_fragment_length);

CrossResult get_cross_stats(std::string& chrom,
                            samFile* fp_a, sam_hdr_t* hdr_a, hts_idx_t* idx_a,
                            samFile* fp_b, sam_hdr_t* hdr_b, hts_idx_t* idx_b,
                            int binsize,
                            int mapq,
                            int max_isize,
                            int tn5_trim,
                            int min_fragment_length,
                            int max_fragment_length);

#endif // PROCESS_BAM_H
