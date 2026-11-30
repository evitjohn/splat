#' @useDynLib splat, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# Chromosome names for a genome build (naming lives in R so a new organism is a one-line change).
.build_chroms <- function(genome) {
  autosomes <- as.character(1:22); sex <- c("X", "Y")
  if (genome %in% c("hg38", "GRCh38")) paste0("chr", c(autosomes, sex))
  else if (genome %in% c("hg19", "GRCh37", "hg18", "GRCh36")) c(autosomes, sex)
  else stop("Unknown genome '", genome, "'. Supported: 'hg38'/'GRCh38' (chr-prefixed) or 'hg19'/'GRCh37'/'hg18'/'GRCh36' (no prefix).", call. = FALSE)
}

#' Process a single BAM file and return binned statistics
#'
#' Wraps the C++ \code{process_bam_file()}. Filters, in order: read-1 MAPQ; |TLEN| <= max_isize;
#' optional mate MAPQ (records paired by name in a sliding window; no name sort or MQ tag needed);
#' Tn5 trim; post-trim length window; shadow filter (same-strand fragments sharing a start or end
#' with a longer fragment); near-duplicate count (same-strand pairs with both ends within
#' \code{near_dup_window} bp minus the opposite-strand chance baseline) and optional removal.
#'
#' @param bam_file path to an indexed, coordinate-sorted, paired-end BAM.
#' @param genome "hg38" / "GRCh38" (chr-prefixed names) or "hg19" / "GRCh37" (unprefixed).
#' @param binsize bin width in bp.
#' @param mapq minimum MAPQ of read 1.
#' @param max_isize maximum |TLEN| in bp (pre-trim).
#' @param tn5_trim bp trimmed from each fragment end (keep >= 10: Tn5 9 bp gap-fill duplication).
#' @param min_fragment_length,max_fragment_length post-trim fragment length window (bp).
#' @param mate_mapq minimum MAPQ of the mate; \code{NULL} = not checked.
#' @param pair_window extra bp beyond max_isize kept in the mate-pairing window.
#'   Default 30 (same as \code{mapq}).
#' @param near_dup_window bp tolerance for the near-duplicate test. Default 2.
#' @param near_dup_filter drop the shorter member of each same-strand near-duplicate pair. Default FALSE
#'   (count only; the model carries the near-duplicates as beta1).
#' @return Named list, one element per chromosome: bin_labels, read_counts, overlaps, max_overlaps,
#'   mean_fragment_length, t_eff, shadow_counts, chrlen, near_dup_same, near_dup_opp, near_dup_removed
#'   (per bin) and mate_low_mapq, mate_missing, n_candidates (per chromosome).
#' @export
process_bam_r <- function(bam_file, genome = "hg38", binsize = 1e6L, mapq = 30L, max_isize = 600L, tn5_trim = 10L,
                          min_fragment_length = 50L, max_fragment_length = 600L,
                          mate_mapq = 30L, pair_window = 1000L, near_dup_window = 2L, near_dup_filter = FALSE) {
  if (!file.exists(bam_file)) stop("BAM file not found: ", bam_file)
  bai <- paste0(bam_file, ".bai")
  if (!file.exists(bai) && !file.exists(sub("\\.bam$", ".bai", bam_file))) stop("BAM index not found: ", bai, "\n  Run: samtools index ", bam_file)
  if (binsize < 1L) stop("binsize must be >= 1"); if (mapq < 0L) stop("mapq must be >= 0")
  if (max_fragment_length <= min_fragment_length) stop("max_fragment_length must be > min_fragment_length")
  process_bam_file(bam_file, as.integer(binsize), as.integer(mapq), as.integer(max_isize), as.integer(tn5_trim),
                   as.integer(min_fragment_length), as.integer(max_fragment_length), .build_chroms(genome),
                   if (is.null(mate_mapq)) -1L else as.integer(mate_mapq), as.integer(pair_window),
                   as.integer(near_dup_window), isTRUE(near_dup_filter))
}

#' Convert process_bam_r() output to one data frame (one row per bin)
#' @param bam_result the list returned by \code{process_bam_r()}.
#' @export
bam_to_df <- function(bam_result) {
  if (length(bam_result) == 0L) return(NULL)
  rows <- lapply(names(bam_result), function(chrom) {
    x <- bam_result[[chrom]]; coords <- do.call(rbind, strsplit(x$bin_labels, ":", fixed = TRUE))
    data.frame(chrom = .chrom_norm(chrom), bin_label = x$bin_labels, start = as.integer(coords[, 1]), end = as.integer(coords[, 2]),
               read_counts = x$read_counts, overlaps = x$overlaps, max_overlaps = x$max_overlaps,
               mean_fragment_length = x$mean_fragment_length, t_eff = x$t_eff, shadow_counts = x$shadow_counts, chrlen = x$chrlen,
               near_dup_same = x$near_dup_same %||% 0L, near_dup_opp = x$near_dup_opp %||% 0L, near_dup_removed = x$near_dup_removed %||% 0L,
               mate_low_mapq = x$mate_low_mapq %||% 0L, mate_missing = x$mate_missing %||% 0L, n_candidates = x$n_candidates %||% NA_integer_,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}
