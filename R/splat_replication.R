#' Replication score and S-phase flag per cell
#'
#' A replicating cell carries more copies of early-replicating DNA than of late-replicating DNA, so its read
#' depth follows the replication timing of the genome. For every cell the read depth per bin is divided by a
#' reference profile, centred per chromosome arm, smoothed over `smooth` bins and regressed on a timing profile.
#' The slope is the replication score: about 0 in G1 and G2 cells, positive through S phase.
#'
#' @param sp splat object after [splat_BiasCorrection()] (needs `bin_coords$splat_mask` and `bin_coords$arm`).
#' @param timing data frame with columns `chrom`, `start`, `timing` (larger = earlier replicating). NULL: the
#'   profile shipped with the package for the object's genome and bin size.
#' @param reference per-bin reference depth: NULL (median over the cells of the object, which assumes that most
#'   cells are not replicating), or cell ids / indices of cells known to be in G1.
#' @param centre subtract the median score of the object's cells (TRUE), which removes an offset shared by the
#'   cells of a library. Set FALSE when `reference` cells are given and the object may hold mostly S-phase cells.
#' @param cutoff cells with a score above `cutoff` are flagged in `cell_meta$s_phase`.
#' @param min_reads cells with fewer masked reads get NA.
#' @param smooth width of the running mean, in bins.
#' @return the splat object with `cell_meta$rt_score` and `cell_meta$s_phase`.
#' @export
splat_replication <- function(sp, timing = NULL, reference = NULL, centre = TRUE, cutoff = 0.4, min_reads = 2e5, smooth = 5L) {
  bc <- sp$bin_coords
  if (is.null(bc$splat_mask) || is.null(bc$arm)) stop("bin_coords needs splat_mask and arm: run splat_BiasCorrection() first.")
  if (is.null(timing)) {
    file <- system.file("extdata", sprintf("%s_%dkb_replication_timing.rds", sp$params$genome, as.integer(as.numeric(sp$params$binsize) / 1e3)), package = "splat")
    if (!nzchar(file)) stop("No replication timing profile shipped for this genome and bin size: supply `timing`.")
    timing <- readRDS(file)
  }
  if (!all(c("chrom", "start", "timing") %in% names(timing))) stop("`timing` needs columns chrom, start, timing.")
  key <- paste(bc$chrom, bc$start)
  ok  <- bc$splat_mask & !(bc$chrom %in% c("chrX", "chrY")) & key %in% paste(timing$chrom, timing$start)
  if (sum(ok) < 1000) stop("Fewer than 1000 bins shared between the object and the timing profile.")
  rt  <- timing$timing[match(key[ok], paste(timing$chrom, timing$start))]; rt <- rt - mean(rt)
  arm <- paste(bc$chrom, bc$arm)[ok]
  N   <- as.matrix(sp$reads[ok, , drop = FALSE]); depth <- colSums(N)
  N   <- sweep(N, 2, pmax(colMeans(N), 1e-9), "/")
  ref_cells <- if (is.null(reference)) which(depth >= min_reads) else .resolve_cells(sp, reference)
  if (length(ref_cells) < 10) stop("Fewer than 10 reference cells.")
  ref <- apply(N[, ref_cells, drop = FALSE], 1, stats::median); ref[ref <= 0] <- NA
  score <- vapply(seq_len(ncol(N)), function(i) {
    if (depth[i] < min_reads) return(NA_real_)
    z <- log((N[, i] + 1e-3) / ref); z[!is.finite(z)] <- NA
    z <- z - stats::ave(z, arm, FUN = function(x) stats::median(x, na.rm = TRUE))
    z <- as.numeric(stats::filter(ifelse(is.na(z), 0, z), rep(1 / smooth, smooth), sides = 2)); z[!is.finite(z)] <- 0
    sum(z * rt) / sum(rt^2)
  }, numeric(1))
  if (centre) score <- score - stats::median(score, na.rm = TRUE)
  cm <- sp$cell_meta; i <- match(cm$cell_id, colnames(sp$reads))
  cm$rt_score <- score[i]; cm$s_phase <- cm$rt_score > cutoff
  sp$cell_meta <- cm
  sp$params$replication <- list(cutoff = cutoff, centre = centre, n_reference = length(ref_cells), n_bins = sum(ok), smooth = smooth)
  sp
}
