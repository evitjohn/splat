#include <Rcpp.h>
#include <string>
#include <vector>
#include "process_bam.h"

using namespace Rcpp;

// SPLAT's overlap statistic is defined on fragments, which single-end data do not observe. Fail loudly.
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
    bam_destroy1(b); sam_hdr_destroy(hdr); sam_close(fp);
    if (seen == 0) stop("No mapped reads found in: " + bam_file);
    if (paired < seen / 2)
        stop("SPLAT requires paired-end data; " + bam_file + " looks single-end (" + std::to_string(paired) + "/" +
             std::to_string(seen) + " of the first records are paired).");
}

static FragFilter make_filter(int mapq, int max_isize, int tn5_trim, int min_fragment_length, int max_fragment_length,
                              int mate_mapq, int pair_window, int near_dup_window, bool near_dup_filter) {
    FragFilter ff;
    ff.mapq = mapq; ff.max_isize = max_isize; ff.tn5_trim = tn5_trim;
    ff.min_fragment_length = min_fragment_length; ff.max_fragment_length = max_fragment_length;
    ff.mate_mapq = mate_mapq; ff.pair_window = pair_window;
    ff.near_dup_window = near_dup_window; ff.near_dup_filter = near_dup_filter;
    return ff;
}

static CharacterVector bin_labels(int nbins, int binsize) {
    CharacterVector lab(nbins);
    for (int i = 0; i < nbins; i++) lab[i] = std::to_string(i * binsize + 1) + ":" + std::to_string((i + 1) * binsize);
    return lab;
}

static List chrom_to_list(const ChromResult& r, int binsize) {
    const auto& mate = std::get<10>(r);
    return List::create(
        Named("bin_labels")           = bin_labels(static_cast<int>(std::get<0>(r).size()), binsize),
        Named("read_counts")          = std::get<0>(r),
        Named("overlaps")             = std::get<1>(r),
        Named("max_overlaps")         = std::get<2>(r),
        Named("mean_fragment_length") = std::get<3>(r),
        Named("t_eff")                = std::get<4>(r),
        Named("shadow_counts")        = std::get<5>(r),
        Named("chrlen")               = std::get<6>(r),
        Named("near_dup_same")        = std::get<7>(r),
        Named("near_dup_opp")         = std::get<8>(r),
        Named("near_dup_removed")     = std::get<9>(r),
        Named("mate_low_mapq")        = mate.size() == 3 ? mate[0] : 0,
        Named("mate_missing")         = mate.size() == 3 ? mate[1] : 0,
        Named("n_candidates")         = mate.size() == 3 ? mate[2] : 0
    );
}

//' Process a single BAM file into binned fragment statistics
//'
//' @param bam_file   Path to an indexed, coordinate-sorted, paired-end BAM.
//' @param binsize    Bin width in bp.
//' @param mapq       Minimum MAPQ of read 1.
//' @param max_isize  Maximum |TLEN| (pre-trim, bp).
//' @param tn5_trim   Bp trimmed from each fragment end (>= 10: Tn5 9 bp gap-fill duplication).
//' @param min_fragment_length,max_fragment_length  Post-trim length window.
//' @param chroms     Chromosome names.
//' @param mate_mapq  Minimum MAPQ of the MATE, checked by pairing records by name inside a
//'   sliding window (no name sort, no MQ tag needed). -1 (default) = not checked.
//' @param pair_window  Extra bp beyond max_isize kept in the pairing window (default 1000).
//' @param near_dup_window  w for the near-duplicate test |dstart| <= w & |dend| <= w (default 2).
//' @param near_dup_filter  Drop the shorter member of each same-strand near-duplicate pair.
//' @return Named list per chromosome: read_counts, overlaps, max_overlaps, mean_fragment_length,
//'   t_eff, shadow_counts, chrlen (as before) plus near_dup_same, near_dup_opp, near_dup_removed
//'   (per bin) and mate_low_mapq, mate_missing, n_candidates (per chromosome).
// [[Rcpp::export]]
List process_bam_file(std::string bam_file, int binsize, int mapq, int max_isize,
                      int tn5_trim = 10, int min_fragment_length = 50, int max_fragment_length = 600,
                      CharacterVector chroms = CharacterVector::create(),
                      int mate_mapq = -1, int pair_window = 1000, int near_dup_window = 2, bool near_dup_filter = false) {
    if (tn5_trim < 10)
        warning("tn5_trim < 10 does not remove the Tn5 9 bp gap-fill duplication; the copy-number signal will be lost.");
    assert_paired_end(bam_file);
    FragFilter ff = make_filter(mapq, max_isize, tn5_trim, min_fragment_length, max_fragment_length, mate_mapq, pair_window, near_dup_window, near_dup_filter);

    samFile* fp = sam_open(bam_file.c_str(), "r");
    if (!fp) stop("Cannot open BAM file: " + bam_file);
    hts_idx_t* idx = sam_index_load(fp, bam_file.c_str());
    if (!idx) { sam_close(fp); stop("Cannot load BAM index for: " + bam_file + "\n  Run: samtools index " + bam_file); }
    sam_hdr_t* hdr = sam_hdr_read(fp);
    if (!hdr) { hts_idx_destroy(idx); sam_close(fp); stop("Cannot read BAM header: " + bam_file); }

    List result;
    for (int ci = 0; ci < chroms.size(); ci++) {
        std::string chrom = Rcpp::as<std::string>(chroms[ci]);
        ChromResult cr = get_stats(chrom, fp, hdr, idx, binsize, ff);
        if (std::get<0>(cr).size() > 0) result[chrom] = chrom_to_list(cr, binsize);
    }
    sam_hdr_destroy(hdr); hts_idx_destroy(idx); sam_close(fp);
    return result;
}

//' Cross-cell overlap baseline for two BAM files
//'
//' Pairwise version of \code{pooled_cross_overlaps()}: overlapping fragment pairs with one
//' member from each cell, per bin.
//' @param bam_a,bam_b paths to two indexed single-cell BAMs.
//' @inheritParams process_bam_file
//' @return per chromosome: cross_overlaps, n_a, n_b, mean_fragment_length, chrlen.
// [[Rcpp::export]]
List cross_cell_overlaps(std::string bam_a, std::string bam_b, int binsize, int mapq, int max_isize,
                         int tn5_trim = 10, int min_fragment_length = 50, int max_fragment_length = 600,
                         CharacterVector chroms = CharacterVector::create(),
                         int mate_mapq = -1, int pair_window = 1000, int near_dup_window = 2, bool near_dup_filter = false) {
    FragFilter ff = make_filter(mapq, max_isize, tn5_trim, min_fragment_length, max_fragment_length, mate_mapq, pair_window, near_dup_window, near_dup_filter);
    samFile* fa = sam_open(bam_a.c_str(), "r"); if (!fa) stop("Cannot open BAM file: " + bam_a);
    samFile* fb = sam_open(bam_b.c_str(), "r"); if (!fb) { sam_close(fa); stop("Cannot open BAM file: " + bam_b); }
    hts_idx_t* ia = sam_index_load(fa, bam_a.c_str()); hts_idx_t* ib = sam_index_load(fb, bam_b.c_str());
    if (!ia || !ib) { if (ia) hts_idx_destroy(ia); if (ib) hts_idx_destroy(ib); sam_close(fa); sam_close(fb); stop("Cannot load BAM index for one of: " + bam_a + ", " + bam_b); }
    sam_hdr_t* ha = sam_hdr_read(fa); sam_hdr_t* hb = sam_hdr_read(fb);
    if (!ha || !hb) { if (ha) sam_hdr_destroy(ha); if (hb) sam_hdr_destroy(hb); hts_idx_destroy(ia); hts_idx_destroy(ib); sam_close(fa); sam_close(fb); stop("Cannot read BAM header"); }
    List result;
    for (int ci = 0; ci < chroms.size(); ci++) {
        std::string chrom = Rcpp::as<std::string>(chroms[ci]);
        CrossResult cr = get_cross_stats(chrom, fa, ha, ia, fb, hb, ib, binsize, ff);
        const auto& cross = std::get<0>(cr); if (cross.size() == 0) continue;
        result[chrom] = List::create(Named("bin_labels") = bin_labels(static_cast<int>(cross.size()), binsize),
            Named("cross_overlaps") = cross, Named("n_a") = std::get<1>(cr), Named("n_b") = std::get<2>(cr),
            Named("mean_fragment_length") = std::get<3>(cr), Named("chrlen") = std::get<4>(cr));
    }
    sam_hdr_destroy(ha); sam_hdr_destroy(hb); hts_idx_destroy(ia); hts_idx_destroy(ib); sam_close(fa); sam_close(fb);
    return result;
}

//' Pooled cross-cell overlaps for a set of BAM files (one library), per bin
//'
//' @param bam_files paths to the indexed single-cell BAMs to pool.
//' @inheritParams process_bam_file
//' @return per chromosome: cross_overlaps, sum_n, sum_n2, mean_fragment_length, chrlen.
//'
//' For every bin: overlapping fragment pairs whose members come from two different cells
//' (overlaps among the pooled fragments minus the within-cell overlaps), the total fragment
//' count, the sum of squared per-cell counts and the pooled mean fragment length. Under
//' independent placement the expected cross count is mean_t * (sum_n^2 - sum_n2) / binsize; the ratio
//' k_cross = cross / that is the empirical per-bin production scale (1 for a perfect bin).
// [[Rcpp::export]]
List pooled_cross_overlaps(CharacterVector bam_files, int binsize, int mapq, int max_isize,
                           int tn5_trim = 10, int min_fragment_length = 50, int max_fragment_length = 600,
                           CharacterVector chroms = CharacterVector::create(),
                           int mate_mapq = -1, int pair_window = 1000, int near_dup_window = 2, bool near_dup_filter = false) {
    FragFilter ff = make_filter(mapq, max_isize, tn5_trim, min_fragment_length, max_fragment_length, mate_mapq, pair_window, near_dup_window, near_dup_filter);
    std::vector<std::string> files = Rcpp::as<std::vector<std::string>>(bam_files);
    List result;
    for (int ci = 0; ci < chroms.size(); ci++) {
        std::string chrom = Rcpp::as<std::string>(chroms[ci]);
        PooledCrossResult pr = get_pooled_cross_stats(chrom, files, binsize, ff);
        const auto& cross = std::get<0>(pr); if (cross.size() == 0) continue;
        result[chrom] = List::create(Named("bin_labels") = bin_labels(static_cast<int>(cross.size()), binsize),
            Named("cross_overlaps") = cross, Named("sum_n") = std::get<1>(pr), Named("sum_n2") = std::get<2>(pr),
            Named("mean_fragment_length") = std::get<3>(pr), Named("chrlen") = std::get<4>(pr));
    }
    return result;
}
