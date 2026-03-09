#include <Rcpp.h>
#include <string>
#include <vector>
#include "process_bam.h"

using namespace Rcpp;

// Canonical human chromosomes
static const std::vector<std::string> HUMAN_CHROMS = {
    "chr1",  "chr2",  "chr3",  "chr4",  "chr5",  "chr6",
    "chr7",  "chr8",  "chr9",  "chr10", "chr11", "chr12",
    "chr13", "chr14", "chr15", "chr16", "chr17", "chr18",
    "chr19", "chr20", "chr21", "chr22", "chrX",  "chrY"
};

// Helper: convert C++ ChromResult to an R list for one chromosome
static List chrom_to_list(const ChromResult& result, int binsize) {
    auto& bin_counts   = std::get<0>(result);
    auto& overlaps     = std::get<1>(result);
    auto& max_overlaps = std::get<2>(result);
    auto& mean_isize   = std::get<3>(result);
    int chrlen         = std::get<4>(result);

    int nbins = bin_counts.size();
    CharacterVector bin_labels(nbins);
    for (int i = 0; i < nbins; i++) {
        int start = i * binsize + 1;
        int end   = (i + 1) * binsize;
        bin_labels[i] = std::to_string(start) + ":" + std::to_string(end);
    }

    return List::create(
        Named("bin_labels")   = bin_labels,
        Named("read_counts")  = bin_counts,
        Named("overlaps")     = overlaps,
        Named("max_overlaps") = max_overlaps,
        Named("mean_isize")   = mean_isize,
        Named("chrlen")       = chrlen
    );
}


//' Process a single BAM file across all canonical chromosomes
//'
//' Opens the BAM file and index once, iterates over chr1-22, chrX, chrY,
//' and returns per-chromosome binned statistics.
//'
//' @param bam_file  Path to the BAM file (.bai index must exist).
//' @param binsize   Bin width in bp.
//' @param mapq      Minimum MAPQ.
//' @param max_isize Maximum absolute insert size.
//' @param tn5_trim  Bp to trim from each fragment end for Tn5 correction.
//' @return Named list with one element per chromosome found.
//' @keywords internal
// [[Rcpp::export]]
List process_bam_file(std::string bam_file,
                      int binsize,
                      int mapq,
                      int max_isize,
                      int tn5_trim = 10) {

    // --- open BAM, index, header ONCE ---
    samFile* fp = sam_open(bam_file.c_str(), "r");
    if (!fp) {
        stop("Cannot open BAM file: " + bam_file);
    }

    hts_idx_t* idx = sam_index_load(fp, bam_file.c_str());
    if (!idx) {
        sam_close(fp);
        stop("Cannot load BAM index for: " + bam_file +
             "\n  Run: samtools index " + bam_file);
    }

    sam_hdr_t* hdr = sam_hdr_read(fp);
    if (!hdr) {
        hts_idx_destroy(idx);
        sam_close(fp);
        stop("Cannot read BAM header: " + bam_file);
    }

    // --- loop chromosomes ---
    List result;

    for (const auto& chrom : HUMAN_CHROMS) {
        std::string chrom_str = chrom;
        ChromResult cr = get_stats(chrom_str, fp, hdr, idx,
                                   binsize, mapq, max_isize, tn5_trim);

        // Only include chromosomes that were found
        if (std::get<0>(cr).size() > 0) {
            result[chrom] = chrom_to_list(cr, binsize);
        }
    }

    // --- clean up ONCE ---
    sam_hdr_destroy(hdr);
    hts_idx_destroy(idx);
    sam_close(fp);

    return result;
}
