#include <Rcpp.h>
#include <string>
#include <vector>
#include "process_bam.h"

using namespace Rcpp;

// Convert a single ChromResult to a named R list.
//
// ChromResult tuple layout (see process_bam.h):
//   0  read_counts          (shadow-adjusted)
//   1  overlaps
//   2  max_overlaps
//   3  mean_fragment_length  E[t]
//   4  t_eff                 E[t²]/E[t]
//   5  shadow_counts         fragments removed per bin
//   6  chrlen
static List chrom_to_list(const ChromResult& result, int binsize) {
    const auto& bin_counts           = std::get<0>(result);
    const auto& overlaps             = std::get<1>(result);
    const auto& max_overlaps         = std::get<2>(result);
    const auto& mean_fragment_length = std::get<3>(result);
    const auto& t_eff                = std::get<4>(result);
    const auto& shadow_counts        = std::get<5>(result);
    int         chrlen               = std::get<6>(result);

    int nbins = bin_counts.size();
    CharacterVector bin_labels(nbins);
    for (int i = 0; i < nbins; i++) {
        int start     = i * binsize + 1;
        int end       = (i + 1) * binsize;
        bin_labels[i] = std::to_string(start) + ":" + std::to_string(end);
    }

    return List::create(
        Named("bin_labels")            = bin_labels,
        Named("read_counts")           = bin_counts,
        Named("overlaps")              = overlaps,
        Named("max_overlaps")          = max_overlaps,
        Named("mean_fragment_length")  = mean_fragment_length,
        Named("t_eff")                 = t_eff,
        Named("shadow_counts")         = shadow_counts,
        Named("chrlen")                = chrlen
    );
}

//' Process a single BAM file into binned fragment statistics
//'
//' @param bam_file             Path to indexed BAM file.
//' @param binsize              Bin width in bp.
//' @param mapq                 Minimum mapping quality.
//' @param max_isize            Maximum raw insert size (pre-trim, bp).
//' @param tn5_trim             Bp trimmed from each fragment end (default 10).
//' @param min_fragment_length  Minimum post-trim fragment length (default 50).
//'                             Fragments shorter than this are discarded.
//' @param max_fragment_length  Maximum post-trim fragment length (default 600).
//'                             Fragments longer than this are likely chimeric
//'                             ligation products and are discarded.
//' @param chroms               Character vector of chromosome names to process.
//'                             Built by \code{.build_chroms(genome)} in R.
//'                             Use \code{"chr1",...,"chrY"} for hg38/GRCh38 and
//'                             \code{"1",...,"Y"} for hg19/GRCh37.
//'
//' @return Named list, one element per chromosome, each containing:
//'   \itemize{
//'     \item \code{read_counts}          — shadow-adjusted fragment count per bin
//'     \item \code{overlaps}             — pairwise overlap count per bin
//'     \item \code{max_overlaps}         — maximum depth per bin
//'     \item \code{mean_fragment_length} — E[t] per bin
//'     \item \code{t_eff}                — E[t²]/E[t] per bin (use in SPLAT model)
//'     \item \code{shadow_counts}        — fragments removed by shadow filter per bin
//'     \item \code{chrlen}               — chromosome length in bp
//'   }
// [[Rcpp::export]]
List process_bam_file(std::string bam_file,
                      int binsize,
                      int mapq,
                      int max_isize,
                      int tn5_trim              = 10,
                      int min_fragment_length   = 50,
                      int max_fragment_length   = 600,
                      CharacterVector chroms    = CharacterVector::create()) {

    samFile* fp = sam_open(bam_file.c_str(), "r");
    if (!fp) stop("Cannot open BAM file: " + bam_file);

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

    List result;
    for (int ci = 0; ci < chroms.size(); ci++) {
        std::string chrom = Rcpp::as<std::string>(chroms[ci]);
        ChromResult cr = get_stats(chrom, fp, hdr, idx,
                                   binsize, mapq, max_isize, tn5_trim,
                                   min_fragment_length, max_fragment_length);
        if (std::get<0>(cr).size() > 0) {
            result[chrom] = chrom_to_list(cr, binsize);
        }
    }

    sam_hdr_destroy(hdr);
    hts_idx_destroy(idx);
    sam_close(fp);

    return result;
}
