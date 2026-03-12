################################################################################
# R/variance_stabilize.R
#
# splat_VS()  -- Freeman-Tukey variance stabilization on GC-corrected
#                reads and overlaps matrices within a splat object.
#
# The Freeman-Tukey transformation stabilizes variance across bins with
# different mean depths, critical for downstream CBS segmentation.
#
# FT(x) = sqrt(x) + sqrt(x + 1)
#
# Reference:
#   Freeman MF, Tukey JW (1950) Transformations related to the angular and
#   the square root. The Annals of Mathematical Statistics 21(4): 607-611.
################################################################################


#' Freeman-Tukey variance stabilization for a splat object
#'
#' Applies the Freeman-Tukey transformation to the GC-corrected read and
#' overlap matrices, producing variance-stabilized versions suitable for
#' CBS segmentation. After transformation, values are centered per cell so
#' that the diploid baseline is approximately zero.
#'
#' @param x A [splat] object that has been through [splat_BiasCorrection()].
#'   Must contain `reads_corrected` (and optionally `overlaps_corrected`).
#' @param center Logical. Subtract per-cell median of usable bins after
#'   transformation so diploid baseline is at 0. Default `TRUE`.
#' @param transform_overlaps Logical. Also transform `overlaps_corrected`?
#'   Default `TRUE` (only applied if `overlaps_corrected` exists).
#'
#' @return A modified [splat] object with additional matrices:
#'   - `reads_vst`: variance-stabilized reads (bins × cells)
#'   - `overlaps_vst`: variance-stabilized overlaps (bins × cells),
#'     if `transform_overlaps = TRUE` and `overlaps_corrected` exists
#'
#' @details
#' **Freeman-Tukey transformation.** `FT(x) = sqrt(x) + sqrt(x + 1)`.
#' Unlike log(x+1), this handles zeros naturally and provides better
#' variance stabilization for count data.
#'
#' **Centering.** When `center = TRUE` (default), each cell's transformed
#' values are shifted so the median of usable bins equals 0:
#'
#' - Values near 0 = diploid baseline (2 copies)
#' - Positive values = gains (>2 copies)
#' - Negative values = losses (<2 copies)
#'
#' **Requires bias correction first.** This function operates on the
#' ratio-scale corrected matrices from [splat_BiasCorrection()], not the
#' raw count matrices.
#'
#' @examples
#' \dontrun{
#' sp <- splat_processBam(bams, genome = "hg38", workers = 8)
#' sp <- splat_BiasCorrection(sp)
#' sp <- splat_VS(sp)
#'
#' # reads_vst is now available
#' dim(sp$reads_vst)
#'
#' # Diploid bins should be near 0
#' median(sp$reads_vst[sp$bin_coords$use_bin, 1], na.rm = TRUE)
#' }
#'
#' @references
#' Freeman MF and Tukey JW (1950) Transformations related to the angular and
#' the square root. *The Annals of Mathematical Statistics* 21(4): 607-611.
#'
#' @export
splat_VS <- function(x,
                     center              = TRUE,
                     transform_overlaps  = TRUE) {

  stopifnot(inherits(x, "splat"))

  if (is.null(x$reads_corrected)) {
    stop("No `reads_corrected` matrix found. ",
         "Run splat_BiasCorrection() first.")
  }

  use_bin <- x$bin_coords$use_bin
  if (is.null(use_bin)) {
    stop("No `use_bin` column in bin_coords. ",
         "Run splat_BiasCorrection() first.")
  }

  nc <- ncol(x$reads_corrected)
  message(sprintf("splat_VS: Freeman-Tukey transformation on %d cells...", nc))

  # ---- transform reads ------------------------------------------------------
  x$reads_vst <- .ft_matrix(x$reads_corrected, use_bin, center)

  # ---- transform overlaps ---------------------------------------------------
  if (transform_overlaps && !is.null(x$overlaps_corrected)) {
    x$overlaps_vst <- .ft_matrix(x$overlaps_corrected, use_bin, center)
    message("  reads_vst and overlaps_vst created.")
  } else {
    message("  reads_vst created.")
  }

  # ---- store params ---------------------------------------------------------
  x$params$variance_stabilize <- list(
    center              = center,
    transform_overlaps  = transform_overlaps,
    timestamp           = Sys.time()
  )

  x
}


#' Apply Freeman-Tukey transformation to a matrix, centering per column
#'
#' @param mat     Numeric matrix (bins × cells).
#' @param use_bin Logical vector of usable bins.
#' @param center  Logical. Subtract per-cell median of usable bins.
#' @return Transformed matrix (same dimensions).
#' @keywords internal
.ft_matrix <- function(mat, use_bin, center) {
  # FT(x) = sqrt(x) + sqrt(x + 1)
  ft <- sqrt(mat) + sqrt(mat + 1)

  if (center) {
    # Subtract per-cell median of usable bins
    for (j in seq_len(ncol(ft))) {
      usable <- use_bin & !is.na(ft[, j])
      if (sum(usable) >= 10L) {
        med <- stats::median(ft[usable, j], na.rm = TRUE)
        ft[, j] <- ft[, j] - med
      }
    }
  }

  round(ft, 6)
}
