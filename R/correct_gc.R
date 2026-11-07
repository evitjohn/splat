################################################################################
# R/correct_gc.R
#
# .correct_gc_vector()  -- LOESS GC bias correction for a single count vector.
# Used internally by splat_BiasCorrection() on each column of the signal
# matrices.
#
# Implements the Benjamini & Speed (2012) bin-level LOESS approach.
################################################################################

#' LOESS GC correction for one cell's count vector
#'
#' @param counts  Numeric vector of bin counts (one cell).
#' @param gc      Numeric vector of GC content per bin.
#' @param use_bin Logical vector indicating usable bins.
#' @param span    LOESS smoothing span.
#' @param min_bins Minimum usable bins required for fitting.
#'
#' @return Numeric vector of GC-corrected counts (ratio scale, median = 1
#'   for usable bins). NA for bins that cannot be corrected.
#' @keywords internal
#' @noRd
.correct_gc_vector <- function(counts, gc, use_bin,
                                span = 0.3, min_bins = 100L) {

  # Identify fitting bins: usable, non-NA GC, counts > 0
  fit_idx <- which(use_bin & !is.na(gc) & !is.na(counts) & counts > 0)

  if (length(fit_idx) < min_bins) {
    return(rep(NA_real_, length(counts)))
  }

  # Fit LOESS
  fit_data <- data.frame(y = counts[fit_idx], gc = gc[fit_idx])

  lo <- tryCatch(
    stats::loess(y ~ gc, data = fit_data, span = span,
                 family = "symmetric", surface = "direct"),
    error = function(e) NULL
  )

  if (is.null(lo)) {
    return(rep(NA_real_, length(counts)))
  }

  # Predict for all bins with non-NA GC
  pred <- rep(NA_real_, length(counts))
  has_gc <- !is.na(gc)
  pred[has_gc] <- suppressWarnings(
    stats::predict(lo, newdata = data.frame(gc = gc[has_gc]))
  )

  # Non-physical predictions
  pred[!is.na(pred) & pred <= 0] <- NA_real_

  # Correct and normalise
  corrected <- counts / pred
  med <- stats::median(corrected[fit_idx], na.rm = TRUE)
  if (!is.na(med) && med > 0) {
    corrected <- corrected / med
  }

  round(corrected, 6)
}
