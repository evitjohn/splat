#ifndef PROCESS_BAM_H
#define PROCESS_BAM_H

#include <vector>
#include <string>
#include <tuple>
#include <utility>
#include <htslib/sam.h>

// ---------------------------------------------------------------------------
// Insert: one trimmed fragment.
// forward_strand = true  → read1 aligned to forward (Watson) strand.
// Required for shadow-fragment filtering, which is strand-aware.
// ---------------------------------------------------------------------------
struct Insert {
    int  start;
    int  end;
    bool forward_strand;
};

struct Event {
    int  pos;
    bool is_start;
};

// ---------------------------------------------------------------------------
// Per-bin fragment-length statistics.
//
//   mean_fragment_length = E[t]        = arithmetic mean of trimmed lengths
//   t_eff                = E[t²]/E[t]  = overlap-corrected effective t
//
// For the SPLAT overlap model use t_eff, not mean_fragment_length.
// Derivation: when fragment lengths vary, the overlap-count-weighted
// effective length is E[t²]/E[t] (size-biased mean). For constant lengths
// the two are equal; for right-skewed DLP+ distributions, t_eff > mean.
// ---------------------------------------------------------------------------
struct FragStats {
    double mean_fragment_length;  // E[t]
    double t_eff;                 // E[t²] / E[t]
};

// ---------------------------------------------------------------------------
// ChromResult: per-chromosome output of get_stats().
//
//   0  read_counts          — fragments per bin (shadow-filtered)
//   1  overlaps             — pairwise overlaps per bin (shadow-filtered)
//   2  max_overlaps         — max simultaneous depth per bin
//   3  mean_fragment_length — E[t] per bin
//   4  t_eff                — E[t²]/E[t] per bin
//   5  shadow_counts        — fragments removed by shadow filter per bin
//   6  chrlen               — chromosome length in bp
// ---------------------------------------------------------------------------
using ChromResult = std::tuple<
    std::vector<int>,      // 0: read_counts
    std::vector<int>,      // 1: overlaps
    std::vector<int>,      // 2: max_overlaps
    std::vector<double>,   // 3: mean_fragment_length
    std::vector<double>,   // 4: t_eff
    std::vector<int>,      // 5: shadow_counts  (NEW)
    int                    // 6: chrlen
>;

// ---------------------------------------------------------------------------
// Function declarations
// ---------------------------------------------------------------------------

bool is_valid_read(bam1_t* b, int min_mapq, int max_isize);

FragStats compute_frag_stats(const std::vector<Insert>& frags);

std::pair<int, int> compute_insert_stats(const std::vector<Insert>& frags);

// Shadow-fragment filter.
// Removes fragments that share a start OR end coordinate with a longer
// fragment of the same strand orientation. These are technical artefacts
// (chimeric ligation products, read-through events) that inflate h_obs.
// Returns: (clean fragments, number of shadows removed).
std::pair<std::vector<Insert>, int>
filter_shadow_fragments(const std::vector<Insert>& frags);

// Main per-chromosome processing function.
// min_fragment_length and max_fragment_length are applied AFTER tn5_trim,
// i.e., on the post-trim fragment length.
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

#endif // PROCESS_BAM_H
