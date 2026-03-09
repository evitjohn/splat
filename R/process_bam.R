#' @useDynLib splat, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

#' Process a single BAM file and return binned statistics
#'
#' Scans a coordinate-sorted, indexed BAM file across all canonical human
#' chromosomes (chr1-22, chrX, chrY) and computes per-bin read counts,
#' pairwise overlaps, maximum overlap depth, and mean insert size.
#'
#' @param bam_file  Character. Path to the BAM file. A `.bai` index must
#'   exist at `<bam_file>.bai`.
#' @param binsize   Integer. Bin width in base pairs (default 500000).
#' @param mapq      Integer. Minimum mapping quality (default 30).
#' @param max_isize Integer. Maximum absolute insert size (default 1000).
#' @param tn5_trim  Integer. Bp to trim from each fragment end for Tn5
#'   correction (default 10). Set to 0 for non-Tn5 libraries.
#'
#' @return A named list, one element per chromosome found. Each element
#'   contains: `bin_labels`, `read_counts`, `overlaps`, `max_overlaps`,
#'   `mean_isize`, `chrlen`.
#'
#' @seealso [bam_to_df()] for converting to a data.frame, [splat_processBam()]
#'   for batch processing.
#'
#' @examples
#' \dontrun{
#' res <- process_bam_r("sample.bam", binsize = 500000L, mapq = 30L)
#' str(res[["chr1"]])
#' }
#'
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
#' Flattens the nested per-chromosome list into a single data.frame with
#' one row per bin.
#'
#' @param bam_result Named list returned by [process_bam_r()].
#'
#' @return A `data.frame` with columns: `chrom`, `bin_label`, `start`, `end`,
#'   `read_counts`, `overlaps`, `max_overlaps`, `mean_isize`, `chrlen`.
#'
#' @examples
#' \dontrun{
#' res <- process_bam_r("sample.bam")
#' df  <- bam_to_df(res)
#' head(df)
#' }
#'
#' @export
bam_to_df <- function(bam_result) {

  rows <- lapply(names(bam_result), function(chrom) {
    x      <- bam_result[[chrom]]
    coords <- do.call(rbind, strsplit(x$bin_labels, ":", fixed = TRUE))

    data.frame(
      chrom        = chrom,
      bin_label    = x$bin_labels,
      start        = as.integer(coords[, 1]),
      end          = as.integer(coords[, 2]),
      read_counts  = x$read_counts,
      overlaps     = x$overlaps,
      max_overlaps = x$max_overlaps,
      mean_isize   = x$mean_isize,
      chrlen       = x$chrlen,
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}
