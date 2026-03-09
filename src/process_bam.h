#ifndef PROCESS_BAM_H
#define PROCESS_BAM_H

#include <vector>
#include <string>
#include <tuple>
#include <htslib/sam.h>

// ---- structures ------------------------------------------------------------

struct Insert {
    int start;
    int end;
};

struct Event {
    int pos;
    bool is_start;
};

// Per-chromosome result: read_counts, overlaps, max_overlaps, mean_isize, chrlen
using ChromResult = std::tuple<
    std::vector<int>,      // read_counts
    std::vector<int>,      // overlaps
    std::vector<int>,      // max_overlaps
    std::vector<double>,   // mean_isize
    int                    // chrlen
>;

// ---- function declarations -------------------------------------------------

bool is_valid_read(bam1_t* b, int min_mapq, int max_isize);

double compute_mean_length(const std::vector<Insert>& frags);

std::pair<int,int> compute_insert_stats(const std::vector<Insert>& frags);

// Process one chromosome given an already-open BAM file handle.
ChromResult get_stats(std::string& chrom,
                      samFile* fp,
                      sam_hdr_t* hdr,
                      hts_idx_t* idx,
                      int binsize,
                      int mapq,
                      int max_isize,
                      int tn5_trim);

#endif // PROCESS_BAM_H
