#' @export
filter_cells <- function(x, min_reads = 50000, min_overlaps = 0,
                         min_fragment_length = 100, max_fragment_length = 800) {
  stopifnot(inherits(x, "splat"))
  cm <- x$cell_meta
  keep <- (cm$n_reads              >= min_reads)              &
          (cm$n_overlaps           >= min_overlaps)           &
          (cm$median_fragment_length >= min_fragment_length)  &
          (cm$median_fragment_length <= max_fragment_length)
  message(sprintf("filter_cells: keeping %d, dropping %d", sum(keep), sum(!keep)))
  if (sum(keep) == 0L) stop("No cells pass QC filters.")
  x[, keep]
}