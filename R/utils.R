#' Keep cells passing basic QC
#'
#' @param x splat object.
#' @param min_reads minimum fragments per cell.
#' @param min_fragment_length,max_fragment_length bounds on the cell's median fragment length (bp).
#' @param max_mapd optional MAPD ceiling (needs cell_meta$mapd from splat_calibrate()).
#' @export
filter_cells <- function(x, min_reads = 50000, min_fragment_length = 100, max_fragment_length = 800, max_mapd = NULL) {
  stopifnot(inherits(x, "splat"))
  cm <- x$cell_meta
  keep <- cm$n_reads >= min_reads & cm$median_fragment_length >= min_fragment_length & cm$median_fragment_length <= max_fragment_length
  if (!is.null(max_mapd) && !is.null(cm$mapd)) keep <- keep & (is.na(cm$mapd) | cm$mapd <= max_mapd)
  keep[is.na(keep)] <- FALSE
  message(sprintf("filter_cells: keeping %d, dropping %d", sum(keep), sum(!keep)))
  if (sum(keep) == 0L) stop("No cells pass QC filters.")
  x[, keep]
}
