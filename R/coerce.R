#' Long-format data frame of a splat object (one row per bin and cell)
#'
#' @param x splat object.
#' @param cells optional subset of cells (ids or indices).
#' @param add_meta join cell_meta columns. Default TRUE.
#' @export
as_tidy <- function(x, cells = NULL, add_meta = TRUE) {
  stopifnot(inherits(x, "splat"))
  if (!is.null(cells)) x <- x[, cells]
  nb <- nrow(x$reads); nc <- ncol(x$reads); cids <- colnames(x$reads)
  df <- data.frame(
    cell_id = rep(cids, each = nb), chrom = rep(x$bin_coords$chrom, nc),
    start = rep(x$bin_coords$start, nc), end = rep(x$bin_coords$end, nc),
    reads = as.vector(x$reads), overlaps = as.vector(x$overlaps),
    mean_fragment_length = as.vector(x$mean_fragment_length), stringsAsFactors = FALSE)
  for (m in c("reads_corrected", "reads_vst", "segment_id", "copy_number"))
    if (!is.null(x[[m]])) df[[m]] <- as.vector(x[[m]])
  for (b in c("gc_content", "mappability", "use_bin", "splat_mask", "k_cross"))
    if (!is.null(x$bin_coords[[b]])) df[[b]] <- rep(x$bin_coords[[b]], nc)
  if (add_meta) df <- merge(df, x$cell_meta, by = "cell_id", all.x = TRUE, sort = FALSE)
  df
}

#' Convert a splat object to a SummarizedExperiment
#' @param x splat object.
#' @export
as_summarized_experiment <- function(x) {
  stopifnot(inherits(x, "splat"))
  pkgs <- c("SummarizedExperiment", "GenomicRanges", "IRanges", "S4Vectors")
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop("Install: BiocManager::install(c(", paste0("'", miss, "'", collapse = ","), "))")
  gr <- GenomicRanges::GRanges(seqnames = x$bin_coords$chrom,
    ranges = IRanges::IRanges(start = x$bin_coords$start, end = x$bin_coords$end))
  S4Vectors::mcols(gr) <- S4Vectors::DataFrame(x$bin_coords[, setdiff(names(x$bin_coords), c("chrom", "start", "end")), drop = FALSE])
  assays <- list(reads = x$reads, overlaps = x$overlaps, mean_fragment_length = x$mean_fragment_length)
  for (m in c("reads_corrected", "reads_vst", "segment_id", "copy_number")) if (!is.null(x[[m]])) assays[[m]] <- x[[m]]
  SummarizedExperiment::SummarizedExperiment(assays = assays, rowRanges = gr,
    colData = S4Vectors::DataFrame(x$cell_meta, row.names = x$cell_meta$cell_id), metadata = x$params)
}
