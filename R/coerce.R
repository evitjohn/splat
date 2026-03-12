#' @export
as_tidy <- function(x, cells = NULL, add_meta = TRUE) {
  stopifnot(inherits(x, "splat"))
  if (!is.null(cells)) x <- x[, cells]
  nb <- nrow(x$reads); nc <- ncol(x$reads); cids <- colnames(x$reads)
  df <- data.frame(
    cell_id = rep(cids, each = nb), chrom = rep(x$bin_coords$chrom, nc),
    start = rep(x$bin_coords$start, nc), end = rep(x$bin_coords$end, nc),
    read_counts = as.vector(x$reads), overlaps = as.vector(x$overlaps),
    max_overlaps = as.vector(x$max_overlaps),
    mean_isize = as.vector(x$mean_isize), stringsAsFactors = FALSE)
  if (!is.null(x$reads_corrected))
    df$reads_corrected <- as.vector(x$reads_corrected)
  if (!is.null(x$overlaps_corrected))
    df$overlaps_corrected <- as.vector(x$overlaps_corrected)
  if ("gc_content" %in% names(x$bin_coords))
    df$gc_content <- rep(x$bin_coords$gc_content, nc)
  if ("use_bin" %in% names(x$bin_coords))
    df$use_bin <- rep(x$bin_coords$use_bin, nc)
  if (add_meta) df <- merge(df, x$cell_meta, by = "cell_id", all.x = TRUE, sort = FALSE)
  df
}

#' @export
as_summarized_experiment <- function(x) {
  stopifnot(inherits(x, "splat"))
  pkgs <- c("SummarizedExperiment", "GenomicRanges", "IRanges", "S4Vectors")
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop("Install: BiocManager::install(c(",
                         paste0("'", miss, "'", collapse = ","), "))")
  gr <- GenomicRanges::GRanges(seqnames = x$bin_coords$chrom,
    ranges = IRanges::IRanges(start = x$bin_coords$start, end = x$bin_coords$end))
  assays <- list(reads = x$reads, overlaps = x$overlaps,
                 max_overlaps = x$max_overlaps, mean_isize = x$mean_isize)
  if (!is.null(x$reads_corrected)) assays$reads_corrected <- x$reads_corrected
  if (!is.null(x$overlaps_corrected)) assays$overlaps_corrected <- x$overlaps_corrected
  SummarizedExperiment::SummarizedExperiment(
    assays = assays, rowRanges = gr,
    colData = S4Vectors::DataFrame(x$cell_meta),
    metadata = x$params)
}
