################################################################################
# sccno.R
#
# Public wrapper for copy number calling.
#
# splat_sccno() is a thin adapter: it runs the splat_v6 engine
# (estimate_phi_neutral() + run_sccno_nb(), defined in splat_v6.R) per cell,
# then reshapes the results onto the `sp` object in the contract the rest of
# the package expects:
#   sp$cn_calls               named list, one segment-level data.frame per cell
#   sp$copy_number             bin x cell integer matrix
#   sp$cell_meta$lambda        per-cell fitted lambda
#   sp$cell_meta$kappa         NA -- splat_v6's model has no kappa term
#   sp$cell_meta$dispersion    per-cell NB dispersion (phi)
#   sp$cell_meta$log_lik       per-cell fitted log-likelihood
#
# Known gap: sp$cn_calls[[cell]] has no cn_entropy / cn_posterior_max columns,
# because splat_v6's model doesn't compute posteriors. splat_plot_cn_uncertainty()
# and the diagnostics plot function will error clearly if called until/unless
# that's added.
################################################################################


#' Multi-cell copy number calling (splat_v6 NB engine)
#'
#' Runs the splat_v6 negative-binomial coordinate-ascent model for every cell
#' in a \code{splat} object, and attaches the results to \code{sp}. Requires
#' that \code{\link{splat_segment}()} has already been run.
#'
#' This currently only wires up \code{model = "nb"}. \code{model = "poisson"}
#' uses a different code path (\code{grid_search_splat()} / \code{run_sccno()}
#' in \code{splat_v6.R}) that has not been adapted to this object contract --
#' calling it will stop with an explicit error rather than silently doing the
#' wrong thing.
#'
#' @param sp        A \code{splat} object with \code{sp$segments} populated
#'                  (i.e. \code{splat_segment()} has already been run).
#' @param model     Currently only \code{"nb"} is supported.
#' @param type      \code{"segments"} (recommended) or \code{"bins"}. Forced to
#'                  \code{"segments"} with a warning if \code{model = "nb"}.
#' @param sex       \code{"male"}, \code{"female"}, or \code{NULL} (default) for
#'                  no sex-aware chrX/chrY handling.
#' @param c_max     Hard ceiling on copy number for autosomal segments. Default 10L.
#' @param phi_min   Cells with NB dispersion phi below this are flagged
#'                  \code{low_quality = TRUE} in their segment table (model still
#'                  runs; results are unreliable). Default 5.0.
#' @param min_bins  Minimum usable bins per segment; \code{NULL} to disable. Default 10L.
#' @param iqr_mult  IQR multiplier for the per-segment outlier filter;
#'                  \code{NULL} to disable.
#' @param t_stat    Which fragment-length statistic to use: \code{"t_eff"}
#'                  (default) or \code{"mean_fragment_length"}.
#' @param gamma     Overlap-weighting exponent passed to the coordinate ascent. Default 1.0.
#' @param workers   Parallel workers via \code{parallel::mclapply()}. Default 1L.
#'                  Falls back to 1 with a warning on Windows.
#'
#' @return \code{sp}, with \code{cn_calls}, \code{copy_number}, and the
#'   \code{cell_meta} columns above populated.
#'
#' @examples
#' \dontrun{
#' sp <- splat_sccno(sp, sex = "female", workers = 8L)
#' sp$cn_calls[["cell_001"]]
#' sp$copy_number[, "cell_001"]
#' sp$cell_meta[, c("cell_id", "lambda", "dispersion", "log_lik")]
#' }
#'
#' @export
splat_sccno <- function(sp,
                         model    = c("nb", "poisson"),
                         type     = c("segments", "bins"),
                         sex      = NULL,
                         c_max    = 10L,
                         phi_min  = 5.0,
                         min_bins = 10L,
                         iqr_mult = NULL,
                         t_stat   = c("t_eff", "mean_fragment_length"),
                         gamma    = 1.0,
                         workers  = 1L) {

  model  <- match.arg(model)
  type   <- match.arg(type)
  t_stat <- match.arg(t_stat)

  if (!inherits(sp, "splat"))
    stop("'sp' must be a splat object.")
  if (is.null(sp$segments) || length(sp$segments) == 0L)
    stop("sp$segments is empty. Run splat_segment() before splat_sccno().")
  if (is.null(sp$segment_id))
    stop("sp$segment_id assay is missing. Run splat_segment() before splat_sccno().")

  if (model != "nb") {
    stop("model = 'poisson' is not wired up in this adapter (splat_v6's ",
         "grid_search_splat()/run_sccno() return a different shape and were ",
         "never reconciled with the sp$cn_calls/copy_number contract). ",
         "Use model = 'nb', or adapt the poisson path explicitly first.")
  }
  if (type == "bins") {
    warning("model='nb' with type='bins' is not recommended. Switching to type='segments'.")
    type <- "segments"
  }

  if (!is.null(sex)) {
    sex <- tolower(sex)
    if (!sex %in% c("male", "female"))
      stop("sex must be 'male', 'female', or NULL.")
  }

  workers <- as.integer(workers)
  if (is.na(workers) || workers < 1L) {
    warning("workers must be a positive integer. Falling back to 1.")
    workers <- 1L
  }
  if (.Platform$OS.type == "windows" && workers > 1L) {
    warning("mclapply() does not support forking on Windows. Falling back to workers = 1.")
    workers <- 1L
  }

  cell_ids <- sp$cell_meta$cell_id
  n_cells  <- length(cell_ids)
  use_bin  <- sp$bin_coords$use_bin

  message(sprintf(
    "splat_sccno: %d cells | model='nb' | sex=%s | c_max=%d | phi_min=%.1f | workers=%d",
    n_cells, if (is.null(sex)) "NULL" else sprintf("'%s'", sex), c_max, phi_min, workers
  ))

  # ---- run the splat_v6 engine, one cell at a time -------------------------
  results <- parallel::mclapply(seq_len(n_cells), function(i) {
    r_bins <- as.numeric(sp$reads[use_bin, i])
    phi    <- estimate_phi_neutral(r_bins)
    run_sccno_nb(sp, i, phi,
                 min_bins = min_bins, iqr_mult = iqr_mult, c_max = c_max,
                 sex = sex, phi_min = phi_min, t_stat = t_stat, gamma = gamma)
  }, mc.cores = workers)
  names(results) <- cell_ids

  # ---- attach results onto sp, matching the existing object contract -------
  sp$cell_meta$lambda     <- NA_real_
  sp$cell_meta$kappa      <- NA_real_   # not estimated by this model
  sp$cell_meta$dispersion <- NA_real_
  sp$cell_meta$log_lik    <- NA_real_

  cn_calls <- vector("list", n_cells)
  names(cn_calls) <- cell_ids
  cn_mat   <- matrix(NA_integer_, nrow = nrow(sp$bin_coords), ncol = n_cells,
                      dimnames = list(NULL, cell_ids))

  n_failed <- 0L
  for (i in seq_len(n_cells)) {
    res <- results[[i]]
    if (is.null(res)) {
      n_failed <- n_failed + 1L
      next
    }

    sp$cell_meta$lambda[i]     <- res$lambda
    sp$cell_meta$dispersion[i] <- res$phi
    sp$cell_meta$log_lik[i]    <- res$ll

    cn_calls[[i]] <- res$segments

    seg_id_i <- sp$segment_id[, i]
    if (!is.null(seg_id_i) && is.data.frame(res$segments) &&
        nrow(res$segments) > 0L && "copy_number" %in% names(res$segments)) {
      cn_mat[, i] <- .sccno_cn_to_bins(res$segments, seg_id_i)
    }
  }

  if (n_failed > 0L)
    warning(sprintf("splat_sccno: %d cell(s) returned NULL and were skipped.", n_failed),
            call. = FALSE)

  sp$cn_calls    <- cn_calls
  sp$copy_number <- cn_mat
  sp
}


#' Propagate segment-level copy number to a per-bin integer vector
#'
#' @param seg_cn  Data frame with \code{segment_id} and \code{copy_number} columns.
#' @param seg_ids Integer vector of per-bin segment membership.
#' @return Integer vector, one copy number per bin (\code{NA} where unavailable).
#' @noRd
.sccno_cn_to_bins <- function(seg_cn, seg_ids) {
  cn_vec <- rep(NA_integer_, length(seg_ids))
  if (nrow(seg_cn) == 0L || !"segment_id" %in% names(seg_cn))
    return(cn_vec)
  lookup        <- setNames(as.integer(seg_cn$copy_number),
                            as.character(seg_cn$segment_id))
  valid         <- !is.na(seg_ids)
  cn_vec[valid] <- lookup[as.character(seg_ids[valid])]
  cn_vec
}
