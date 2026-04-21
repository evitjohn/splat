#' @useDynLib splat, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

#' Process a single BAM file and return binned statistics
#'
#' @param bam_file  Character. Path to the BAM file (`.bai` index must exist).
#' @param binsize   Integer. Bin width in bp (default 500000).
#' @param mapq      Integer. Minimum mapping quality (default 30).
#' @param max_isize Integer. Maximum absolute insert size (default 1000).
#' @param tn5_trim  Integer. Bp to trim from each fragment end (default 10).
#'
#' @return A named list, one element per chromosome found.
#' @seealso [bam_to_df()], [splat_processBam()]
#' @export
process_bam_r <- function(bam_file,
                           binsize   = 500000L,
                           mapq      = 30L,
                           max_isize = 1000L,
                           tn5_trim  = 10L) {

  if (!file.exists(bam_file))
    stop("BAM file not found: ", bam_file)

  bai <- paste0(bam_file, ".bai")
  if (!file.exists(bai))
    stop("BAM index not found: ", bai,
         "\n  Run: samtools index ", bam_file)

  binsize   <- as.integer(binsize)
  mapq      <- as.integer(mapq)
  max_isize <- as.integer(max_isize)
  tn5_trim  <- as.integer(tn5_trim)

  if (binsize < 1L)   stop("binsize must be >= 1")
  if (mapq < 0L)      stop("mapq must be >= 0")
  if (max_isize < 1L) stop("max_isize must be >= 1")
  if (tn5_trim < 0L)  stop("tn5_trim must be >= 0")

  process_bam_file(bam_file, binsize, mapq, max_isize, tn5_trim)
}


#' Convert process_bam_r() output to a tidy data frame
#'
#' Columns:
#'   chrom, bin_label, start, end,
#'   read_counts, overlaps, max_overlaps,
#'   mean_fragment_length,   # E[t]        per bin — replaces mean_isize
#'   t_eff,                  # E[t²]/E[t]  per bin — use this in SPLAT model
#'   chrlen
#'
#' mean_fragment_length is the mean trimmed fragment length per bin.
#' t_eff is the overlap-corrected effective t: E[t²]/E[t].
#' For the SPLAT overlap likelihood, always use t_eff, not mean_fragment_length.
#' For equal-length fragments they are identical; for variable lengths t_eff > mean.
#'
#' @param bam_result Named list returned by [process_bam_r()].
#' @return A `data.frame`.
#' @export
bam_to_df <- function(bam_result) {

  rows <- lapply(names(bam_result), function(chrom) {
    x      <- bam_result[[chrom]]
    coords <- do.call(rbind, strsplit(x$bin_labels, ":", fixed = TRUE))

    data.frame(
      chrom                = chrom,
      bin_label            = x$bin_labels,
      start                = as.integer(coords[, 1]),
      end                  = as.integer(coords[, 2]),
      read_counts          = x$read_counts,
      overlaps             = x$overlaps,
      max_overlaps         = x$max_overlaps,
      mean_fragment_length = x$mean_fragment_length,  # renamed from mean_isize
      t_eff                = x$t_eff,                 # new: E[t²]/E[t]
      chrlen               = x$chrlen,
      stringsAsFactors     = FALSE
    )
  })

  do.call(rbind, rows)
}
