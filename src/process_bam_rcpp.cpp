#include <Rcpp.h>
#include <string>
#include <vector>
#include "process_bam.h"

using namespace Rcpp;

// ---------------------------------------------------------------------------
// assert_paired_end
//
// NEW. SPLAT's overlap statistic is defined on FRAGMENTS -- the span between
// two Tn5 insertion sites -- which single-end sequencing does not observe.
// The read filters silently reject every SE record (mtid = -1, BAM_FREAD1
// unset, isize = 0), so an SE library used to return all-zero matrices with no
// error. Fail loudly instead.
// ---------------------------------------------------------------------------
static void assert_paired_end(const std::string& bam_file, int n_check = 2000) {
    samFile* fp = sam_open(bam_file.c_str(), "r");
    if (!fp) stop("Cannot open BAM file: " + bam_file);
    sam_hdr_t* hdr = sam_hdr_read(fp);
    if (!hdr) { sam_close(fp); stop("Cannot read BAM header: " + bam_file); }

    bam1_t* b = bam_init1();
    int seen = 0, paired = 0;
    while (seen < n_check && sam_read1(fp, hdr, b) >= 0) {
        if (b->core.flag & BAM_FUNMAP) continue;
        seen++;
        if (b->core.flag & BAM_FPAIRED) paired++;
    }
    bam_destroy1(b);
    sam_hdr_destroy(hdr);
    sam_close(fp);

    if (seen == 0) stop("No mapped reads found in: " + bam_file);
    if (paired < seen / 2) {
        stop("SPLAT requires paired-end data; " + bam_file +
             " looks single-end (" + std::to_string(paired) + "/" +
             std::to_string(seen) + " of the first records are paired).\n"
             "  The overlap model needs the fragment span between two Tn5 "
             "insertion sites, which SE reads do not observe.");
    }
}

// ---------------------------------------------------------------------------
// chrom_to_list -- tuple layout unchanged from the previous version.
// ---------------------------------------------------------------------------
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
//' @param bam_file             Path to indexed BAM file (paired-end).
//' @param binsize              Bin width in bp.
//' @param mapq                 Minimum mapping quality.
//' @param max_isize            Maximum raw insert size (pre-trim, bp).
//' @param tn5_trim             Bp trimmed from each fragment end (default 10).
//'                             Must be >= 10: Tn5 leaves a 9 bp gap-fill
//'                             duplication, so adjacent tiles from the same
//'                             DNA copy overlap by 9 bp in reference
//'                             coordinates. At tn5_trim = 0 the exclusion
//'                             signal is destroyed.
//' @param min_fragment_length  Minimum post-trim fragment length (default 50).
//' @param max_fragment_length  Maximum post-trim fragment length (default 600).
//' @param chroms               Character vector of chromosome names.
//'
//' @return Named list, one element per chromosome, each containing:
//'   \itemize{
//'     \item \code{read_counts}          - shadow-adjusted fragment count per bin
//'     \item \code{overlaps}             - pairwise overlap count per bin
//'     \item \code{max_overlaps}         - maximum depth per bin
//'     \item \code{mean_fragment_length} - E[t] per bin. USE THIS as the model t.
//'     \item \code{t_eff}                - E[t^2]/E[t] per bin. QC only; do NOT
//'           use in the overlap model (inflates t by 1 + CV^2, ~1.14 in DLP+).
//'     \item \code{shadow_counts}        - fragments removed by shadow filter
//'     \item \code{chrlen}               - chromosome length in bp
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

    if (tn5_trim < 10) {
        warning("tn5_trim < 10 does not remove the Tn5 9 bp gap-fill "
                "duplication; adjacent same-copy fragments will be counted "
                "as overlapping and the copy-number signal will be lost.");
    }

    assert_paired_end(bam_file);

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


//' Cross-cell overlap baseline for two BAM files
//'
//' Counts overlapping fragment pairs where one fragment comes from cell A and
//' the other from cell B. Two different cells are independent DNA copies with
//' no shared tiling constraint, so the normalised statistic
//'
//' \deqn{k_{cross} = \frac{\sum h_{AB}}{\sum 2\,\bar t\, n_A n_B / L}}
//'
//' equals 1 under independent placement. Divide the within-cell k by it to
//' absorb residual error in effective mappable length, GC and bin-edge
//' truncation. Requires only two or more cells, so it works on datasets with
//' no ground truth.
//'
//' @param bam_a,bam_b          Paths to two indexed single-cell BAM files.
//' @param binsize,mapq,max_isize,tn5_trim,min_fragment_length,max_fragment_length
//'   As in \code{process_bam_file}. Must match the values used there.
//' @param chroms               Character vector of chromosome names.
//'
//' @return Named list, one element per chromosome, each containing
//'   \code{cross_overlaps}, \code{n_a}, \code{n_b},
//'   \code{mean_fragment_length} (pooled E[t]) and \code{chrlen}.
// [[Rcpp::export]]
List cross_cell_overlaps(std::string bam_a,
                         std::string bam_b,
                         int binsize,
                         int mapq,
                         int max_isize,
                         int tn5_trim              = 10,
                         int min_fragment_length   = 50,
                         int max_fragment_length   = 600,
                         CharacterVector chroms    = CharacterVector::create()) {

    samFile* fa = sam_open(bam_a.c_str(), "r");
    if (!fa) stop("Cannot open BAM file: " + bam_a);
    samFile* fb = sam_open(bam_b.c_str(), "r");
    if (!fb) { sam_close(fa); stop("Cannot open BAM file: " + bam_b); }

    hts_idx_t* ia = sam_index_load(fa, bam_a.c_str());
    hts_idx_t* ib = sam_index_load(fb, bam_b.c_str());
    if (!ia || !ib) {
        if (ia) hts_idx_destroy(ia);
        if (ib) hts_idx_destroy(ib);
        sam_close(fa); sam_close(fb);
        stop("Cannot load BAM index for one of: " + bam_a + ", " + bam_b);
    }

    sam_hdr_t* ha = sam_hdr_read(fa);
    sam_hdr_t* hb = sam_hdr_read(fb);
    if (!ha || !hb) {
        if (ha) sam_hdr_destroy(ha);
        if (hb) sam_hdr_destroy(hb);
        hts_idx_destroy(ia); hts_idx_destroy(ib);
        sam_close(fa); sam_close(fb);
        stop("Cannot read BAM header for one of: " + bam_a + ", " + bam_b);
    }

    List result;
    for (int ci = 0; ci < chroms.size(); ci++) {
        std::string chrom = Rcpp::as<std::string>(chroms[ci]);
        CrossResult cr = get_cross_stats(chrom, fa, ha, ia, fb, hb, ib,
                                         binsize, mapq, max_isize, tn5_trim,
                                         min_fragment_length,
                                         max_fragment_length);
        const auto& cross = std::get<0>(cr);
        if (cross.size() == 0) continue;

        int nbins = cross.size();
        CharacterVector bin_labels(nbins);
        for (int i = 0; i < nbins; i++) {
            bin_labels[i] = std::to_string(i * binsize + 1) + ":" +
                            std::to_string((i + 1) * binsize);
        }

        result[chrom] = List::create(
            Named("bin_labels")           = bin_labels,
            Named("cross_overlaps")       = cross,
            Named("n_a")                  = std::get<1>(cr),
            Named("n_b")                  = std::get<2>(cr),
            Named("mean_fragment_length") = std::get<3>(cr),
            Named("chrlen")               = std::get<4>(cr)
        );
    }

    sam_hdr_destroy(ha); sam_hdr_destroy(hb);
    hts_idx_destroy(ia); hts_idx_destroy(ib);
    sam_close(fa); sam_close(fb);

    return result;
}
