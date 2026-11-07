################################################################################
# R/variance_stabilize.R
#
# splat_VS()  -- variance-stabilised tracks for segmentation.
#
# The segmenter needs a per-bin signal whose noise is roughly constant across
# copy-number levels and across cells. Three transforms:
#
#   "ft_counts"  (default)  Freeman-Tukey on GC-corrected COUNTS:
#                           FT(x) = sqrt(x) + sqrt(x + 1), x = reads_corrected * median raw depth.
#                           For Poisson-like counts Var[FT(x)] ~ 1 whatever the mean, so the
#                           noise is the same in a 1-copy and a 4-copy segment and the same in
#                           a 50-read/bin and a 300-read/bin cell.
#   "log2_ratio"            log2(reads_corrected + eps), eps = 0.5 / median raw depth.
#                           Standard copy-number track; variance ~ 1/(depth * ratio).
#   "ft_ratio"              FT applied to the median-1 ratio. Kept for reproducibility of
#                           older objects. FT evaluated near x = 1 is
#                           almost linear, so this neither stabilises variance across levels
#                           nor equalises cells of different depth. Not recommended.
#
# All transforms are centred per cell (median of usable bins = 0) when center = TRUE.
################################################################################

#' Variance stabilisation for a splat object
#'
#' @param x A \code{splat} object after [splat_BiasCorrection()] (needs `reads_corrected`).
#' @param transform "ft_counts" (default), "log2_ratio" or "ft_ratio" (older objects). See file header.
#' @param center subtract the per-cell median of usable bins. Default TRUE.
#' @param transform_overlaps also transform `overlaps_corrected` (only needed if you intend to
#'   segment on overlaps; the default segmentation is reads-only). Default FALSE.
#' @return the object with `reads_vst` (and optionally `overlaps_vst`), bins x cells.
#' @export
splat_VS <- function(x, transform = c("ft_counts", "log2_ratio", "ft_ratio"),
                     center = TRUE, transform_overlaps = FALSE) {
  stopifnot(inherits(x, "splat"))
  transform <- match.arg(transform)
  if (is.null(x$reads_corrected)) stop("No `reads_corrected` matrix found. Run splat_BiasCorrection() first.")
  use_bin <- x$bin_coords$use_bin
  if (is.null(use_bin)) stop("No `use_bin` column in bin_coords. Run splat_BiasCorrection() first.")
  message(sprintf("splat_VS: %s on %d cells...", transform, ncol(x$reads_corrected)))

  x$reads_vst <- .vst_matrix(x$reads_corrected, x$reads, use_bin, transform, center)
  if (transform_overlaps && !is.null(x$overlaps_corrected))
    x$overlaps_vst <- .vst_matrix(x$overlaps_corrected, x$overlaps, use_bin, transform, center)

  x$params$variance_stabilize <- list(transform = transform, center = center,
                                      transform_overlaps = transform_overlaps, timestamp = Sys.time())
  x
}

#' @keywords internal
#' @noRd
.vst_matrix <- function(ratio, raw, use_bin, transform, center) {
  out <- matrix(NA_real_, nrow(ratio), ncol(ratio), dimnames = dimnames(ratio))
  for (j in seq_len(ncol(ratio))) {
    rj <- ratio[, j]; ok <- use_bin & is.finite(rj)
    depth <- stats::median(raw[use_bin, j], na.rm = TRUE)      # raw reads per usable bin
    v <- switch(transform,
      ft_counts  = { cnt <- pmax(rj * depth, 0); sqrt(cnt) + sqrt(cnt + 1) },
      log2_ratio = log2(pmax(rj, 0) + 0.5 / max(depth, 1)),
      ft_ratio   = sqrt(pmax(rj, 0)) + sqrt(pmax(rj, 0) + 1))
    v[!is.finite(v)] <- NA
    if (center && sum(ok) >= 10L) v <- v - stats::median(v[ok], na.rm = TRUE)
    out[, j] <- v
  }
  round(out, 6)
}
