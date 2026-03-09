#' Filter a splat object by QC thresholds
#'
#' Removes cells failing quality-control thresholds. Returns a new splat
#' object with only passing cells.
#'
#' @param x            A `splat` object.
#' @param min_reads    Minimum total reads per cell (default 50000).
#' @param min_overlaps Minimum total overlaps per cell (default 0).
#' @param min_isize    Minimum median insert size (default 100).
#' @param max_isize    Maximum median insert size (default 800).
#'
#' @return A filtered `splat` object.
#' @export
filter_cells <- function(x,
                         min_reads    = 50000,
                         min_overlaps = 0,
                         min_isize    = 100,
                         max_isize    = 800) {
  stopifnot(inherits(x, "splat"))

  cm   <- x$cell_meta
  keep <- (cm$n_reads      >= min_reads) &
          (cm$n_overlaps   >= min_overlaps) &
          (cm$median_isize >= min_isize) &
          (cm$median_isize <= max_isize)

  n_drop <- sum(!keep)
  n_keep <- sum(keep)
  message(sprintf("filter_cells: keeping %d, dropping %d", n_keep, n_drop))

  if (n_keep == 0L) stop("No cells pass the QC filters.")
  x[, keep]
}
