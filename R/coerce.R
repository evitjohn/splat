#' Convert a splat object to a tidy (long) data.frame
#'
#' Produces a data.frame with one row per bin-cell combination, compatible
#' with dplyr and ggplot2.
#'
#' @param x     A `splat` object.
#' @param cells Optional integer, logical, or character vector to subset cells.
#' @param add_meta Logical. Merge `cell_meta` columns (default `TRUE`).
#'
#' @return A `data.frame` with columns `cell_id`, `chrom`, `start`, `end`,
#'   `read_counts`, `overlaps`, `max_overlaps`, `mean_isize`, and optionally
#'   `cell_meta` columns.
#'
#' @examples
#' \dontrun{
#' library(ggplot2)
#' tidy_df <- as_tidy(sp, cells = 1:5)
#' ggplot(tidy_df, aes(start, read_counts)) +
#'   geom_point(size = 0.2) +
#'   facet_grid(cell_id ~ chrom, scales = "free_x")
#' }
#'
#' @export
as_tidy <- function(x, cells = NULL, add_meta = TRUE) {
  stopifnot(inherits(x, "splat"))
  if (!is.null(cells)) x <- x[, cells]

  nb <- nrow(x$reads)
  nc <- ncol(x$reads)
  cids <- colnames(x$reads)

  df <- data.frame(
    cell_id      = rep(cids, each = nb),
    chrom        = rep(x$bin_coords$chrom, times = nc),
    start        = rep(x$bin_coords$start, times = nc),
    end          = rep(x$bin_coords$end, times = nc),
    read_counts  = as.vector(x$reads),
    overlaps     = as.vector(x$overlaps),
    max_overlaps = as.vector(x$max_overlaps),
    mean_isize   = as.vector(x$mean_isize),
    stringsAsFactors = FALSE
  )

  if (add_meta) {
    df <- merge(df, x$cell_meta, by = "cell_id", all.x = TRUE, sort = FALSE)
  }
  df
}


#' Convert a splat object to SummarizedExperiment
#'
#' Creates a `RangedSummarizedExperiment` with four assays (reads, overlaps,
#' max_overlaps, mean_isize), `rowRanges` from bin_coords, and `colData`
#' from cell_meta.
#'
#' @param x A `splat` object.
#' @return A `RangedSummarizedExperiment`.
#'
#' @examples
#' \dontrun{
#' se <- as_summarized_experiment(sp)
#' SummarizedExperiment::assay(se, "reads")[1:5, 1:3]
#' }
#'
#' @export
as_summarized_experiment <- function(x) {
  stopifnot(inherits(x, "splat"))

  pkgs <- c("SummarizedExperiment", "GenomicRanges", "IRanges", "S4Vectors")
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0L) {
    stop("Install Bioconductor packages:\n  BiocManager::install(c(",
         paste0("'", missing, "'", collapse = ", "), "))")
  }

  gr <- GenomicRanges::GRanges(
    seqnames = x$bin_coords$chrom,
    ranges   = IRanges::IRanges(start = x$bin_coords$start,
                                end   = x$bin_coords$end)
  )

  SummarizedExperiment::SummarizedExperiment(
    assays    = list(reads        = x$reads,
                     overlaps     = x$overlaps,
                     max_overlaps = x$max_overlaps,
                     mean_isize   = x$mean_isize),
    rowRanges = gr,
    colData   = S4Vectors::DataFrame(x$cell_meta),
    metadata  = x$params
  )
}
