################################################################################
# sccno.R
#
# Multi-cell SCCNO wrapper for the splat package.
#
# Public function:
#   splat_sccno()             — runs .sccno_run() for every cell, stores results
#
# Splat-specific internal helpers:
#   .sccno_build_df_bins()    — assemble df_bins from splat matrices for one cell
#   .sccno_cn_to_bins()       — propagate segment CN to bin-level integer vector
#   .sccno_extract_params()   — pull scalar outputs from sccno_result into a list
#
# Algorithm internals live in sccno_core.R (.sccno_run() and friends).
################################################################################


#' Multi-cell copy number calling with SCCNO
#'
#' Runs the SCCNO algorithm (Single-Cell Copy-Number calling with Overlaps)
#' for every cell in a \code{splat} object. Requires that
#' \code{\link{splat_segment}()} has already been run.
#'
#' Two orthogonal axes control the statistical model:
#'
#' \describe{
#'   \item{\code{model}}{Distribution family for both reads and overlaps:
#'     \code{"negbinom"} (default) or \code{"poisson"}.}
#'   \item{\code{use_kappa}}{Whether to estimate the background overlap rate κ.
#'     \code{TRUE} (default) estimates κ hierarchically from CN=1/0/2 segments.
#'     \code{FALSE} forces κ = 0; \code{region_specific_kappa} and
#'     \code{em_refine_kappa} are ignored.}
#' }
#'
#' Results always overwrite any previous \code{splat_sccno()} run. The full
#' model specification is recorded in \code{sp$params$sccno}.
#'
#' @param sp A \code{splat} object that has been through
#'   \code{\link{splat_segment}()}.
#' @param model Character. One of \code{"negbinom"} (default) or
#'   \code{"poisson"}.
#' @param use_kappa Logical. Estimate background overlap rate κ? Default
#'   \code{TRUE}. \code{FALSE} forces κ = 0.
#' @param gender Character or \code{NULL}. Sample sex applied uniformly.
#'   \code{"male"} uses chrX/Y as CN=1 κ anchors. Default \code{NULL}.
#' @param t_eff Numeric or \code{NULL}. Effective fragment overlap length in bp.
#'   \code{NULL} (default) uses \code{2 * median_isize} per cell from
#'   \code{sp$cell_meta}; falls back to 400 bp if absent.
#' @param c_max Integer. Maximum copy number. Default \code{50L}.
#' @param region_specific_kappa Logical. Default \code{TRUE}. Ignored when
#'   \code{use_kappa = FALSE}.
#' @param em_refine_kappa Logical. Default \code{TRUE}. Ignored when
#'   \code{use_kappa = FALSE}.
#' @param lambda_prior_strength Numeric in \[0,1\]. Bayesian prior anchoring λ.
#'   Default \code{0.5}.
#' @param max_iter Integer. Maximum coordinate-ascent iterations. Default
#'   \code{100L}.
#' @param tol Numeric. Convergence tolerance. Default \code{1e-4}.
#' @param workers Integer. Parallel workers. Default \code{1L}.
#' @param verbose Logical. Default \code{FALSE}.
#'
#' @return The input \code{splat} object with additions:
#'   \describe{
#'     \item{\code{sp$cn_calls}}{Named list, one segment-level data.frame per
#'       successfully called cell, with columns \code{copy_number},
#'       \code{cn_entropy}, \code{cn_posterior_max}, \code{kappa_local},
#'       \code{lambda_local}.}
#'     \item{\code{copy_number} assay}{Integer matrix (bins x cells).}
#'     \item{\code{sp$cell_meta}}{New columns: \code{lambda}, \code{kappa},
#'       \code{dispersion}, \code{t_eff}, \code{log_lik},
#'       \code{sccno_converged}, \code{sccno_iterations}.}
#'     \item{\code{sp$params$sccno}}{Full model spec and timestamp.}
#'   }
#'
#' @examples
#' \dontrun{
#' sp <- splat_sccno(sp)
#' sp <- splat_sccno(sp, model = "poisson", use_kappa = FALSE)
#' sp <- splat_sccno(sp, workers = 8L)
#' sp$cn_calls[["cell_001"]]
#' sp$copy_number[, "cell_001"]
#' sp$cell_meta[, c("cell_id", "lambda", "kappa", "log_lik")]
#' }
#'
#' @seealso \code{\link{splat_segment}()}
#' @export
splat_sccno <- function(sp,
                        model                 = c("negbinom", "poisson"),
                        use_kappa             = TRUE,
                        gender                = NULL,
                        t_eff                 = NULL,
                        c_max                 = 50L,
                        region_specific_kappa = TRUE,
                        em_refine_kappa       = TRUE,
                        lambda_prior_strength = 0.5,
                        max_iter              = 100L,
                        tol                   = 1e-4,
                        workers               = 1L,
                        verbose               = FALSE) {

  model <- match.arg(model)

  if (!inherits(sp, "splat"))
    stop("'sp' must be a splat object.")
  if (is.null(sp$segments) || length(sp$segments) == 0L)
    stop("sp$segments is empty. Run splat_segment() before splat_sccno().")
  if (is.null(sp$segment_id))
    stop("sp$segment_id assay is missing. Run splat_segment() before splat_sccno().")

  use_negbinom <- (model == "negbinom")
  kappa_arg    <- if (!use_kappa) 0 else NULL
  rsk_arg      <- if (!use_kappa) FALSE else region_specific_kappa
  emk_arg      <- if (!use_kappa) FALSE else em_refine_kappa

  cell_ids <- sp$cell_meta$cell_id
  n_cells  <- length(cell_ids)
  callable <- intersect(cell_ids, names(sp$segments))
  n_skip   <- n_cells - length(callable)

  if (length(callable) == 0L)
    stop("No cells have segmentation results. Run splat_segment() first.")
  if (n_skip > 0L)
    message("splat_sccno: ", n_skip, " cell(s) skipped — no segmentation results.")
  if (verbose)
    message("splat_sccno: ", length(callable), " cells | model=", model,
            " | use_kappa=", use_kappa, " | workers=", workers)

  reads_mat  <- sp$reads
  ov_mat     <- sp$overlaps
  bin_coords <- sp$bin_coords
  cell_meta  <- sp$cell_meta
  seg_id_mat <- sp$segment_id

  # ── Parallel loop ─────────────────────────────────────────────────────────

  results <- parallel::mclapply(callable, function(cell_id) {

    t_eff_cell <- if (!is.null(t_eff)) {
      t_eff
    } else {
      mi <- cell_meta$median_isize[cell_meta$cell_id == cell_id]
      if (length(mi) == 1L && is.finite(mi)) 2 * mi else 400
    }

    segs    <- sp$segments[[cell_id]]
    df_bins <- .sccno_build_df_bins(cell_id, reads_mat, ov_mat,
                                    bin_coords, cell_meta)

    tryCatch(
      .sccno_run(
        segments              = segs,
        df_bins               = df_bins,
        t_eff                 = t_eff_cell,
        kappa                 = kappa_arg,
        gender                = gender,
        use_negbinom          = use_negbinom,
        region_specific_kappa = rsk_arg,
        em_refine_kappa       = emk_arg,
        c_max                 = c_max,
        max_iter              = max_iter,
        tol                   = tol,
        lambda_prior_strength = lambda_prior_strength,
        verbose               = verbose
      ),
      error = function(e) {
        warning("splat_sccno: failed for cell '", cell_id, "': ",
                conditionMessage(e), call. = FALSE)
        NULL
      }
    )

  }, mc.cores = workers)

  names(results) <- callable

  # ── Collect ───────────────────────────────────────────────────────────────

  n_bins   <- nrow(bin_coords)
  cn_mat   <- matrix(NA_integer_, nrow = n_bins, ncol = n_cells,
                     dimnames = list(rownames(reads_mat), cell_ids))
  cn_calls <- vector("list", n_cells)
  names(cn_calls) <- cell_ids
  n_failed <- 0L

  for (cell_id in callable) {
    res <- results[[cell_id]]
    ci  <- which(cell_ids == cell_id)

    if (!is.null(res)) {
      cn_calls[[cell_id]] <- res$segments
      cn_mat[, ci]        <- .sccno_cn_to_bins(
        seg_cn  = res$segments[, c("segment_id", "copy_number"), drop = FALSE],
        seg_ids = seg_id_mat[, ci]
      )
    } else {
      n_failed <- n_failed + 1L
    }
  }

  cn_calls <- cn_calls[!vapply(cn_calls, is.null, logical(1L))]

  n_ok <- length(callable) - n_failed
  message("splat_sccno: ", n_ok, "/", n_cells, " cells called successfully",
          if (n_failed > 0L) paste0(" (", n_failed, " failed — see warnings)")
          else "")

  # ── Update cell_meta ──────────────────────────────────────────────────────

  sp$cell_meta$lambda           <- NA_real_
  sp$cell_meta$kappa            <- NA_real_
  sp$cell_meta$dispersion       <- NA_real_
  sp$cell_meta$t_eff            <- NA_real_
  sp$cell_meta$log_lik          <- NA_real_
  sp$cell_meta$sccno_converged  <- NA
  sp$cell_meta$sccno_iterations <- NA_integer_

  for (cell_id in names(cn_calls)) {
    ci <- which(cell_ids == cell_id)
    p  <- .sccno_extract_params(results[[cell_id]])
    sp$cell_meta$lambda[ci]           <- p$lambda
    sp$cell_meta$kappa[ci]            <- p$kappa
    sp$cell_meta$dispersion[ci]       <- p$dispersion
    sp$cell_meta$t_eff[ci]            <- p$t_eff
    sp$cell_meta$log_lik[ci]          <- p$log_lik
    sp$cell_meta$sccno_converged[ci]  <- p$converged
    sp$cell_meta$sccno_iterations[ci] <- p$iterations
  }

  # ── Store ─────────────────────────────────────────────────────────────────

  sp$cn_calls    <- cn_calls
  sp$copy_number <- cn_mat

  sp$params$sccno <- list(
    model                 = model,
    use_kappa             = use_kappa,
    gender                = gender,
    t_eff_source          = if (is.null(t_eff)) "per_cell_median_isize"
                            else "user_supplied",
    t_eff_user            = t_eff,
    c_max                 = c_max,
    region_specific_kappa = region_specific_kappa,
    em_refine_kappa       = em_refine_kappa,
    lambda_prior_strength = lambda_prior_strength,
    max_iter              = max_iter,
    tol                   = tol,
    workers               = workers,
    timestamp             = Sys.time()
  )

  sp
}


# ==============================================================================
# Splat-specific internal helpers
# ==============================================================================

#' Assemble df_bins for one cell from splat matrices
#'
#' Columns produced: chrom, start, end (+ all bin_coords columns),
#' read_counts, overlaps — matching what .sccno_run() expects.
#' @noRd
.sccno_build_df_bins <- function(cell_id, reads_mat, ov_mat,
                                  bin_coords, cell_meta) {
  ci             <- which(colnames(reads_mat) == cell_id)
  df             <- bin_coords
  df$read_counts <- reads_mat[, ci]
  df$overlaps    <- ov_mat[, ci]
  df
}


#' Propagate segment CN to a bin-level integer vector via segment_id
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


#' Extract scalar parameters from a sccno_result list
#' @noRd
.sccno_extract_params <- function(res) {
  if (is.null(res))
    return(list(lambda = NA_real_, kappa = NA_real_, dispersion = NA_real_,
                t_eff = NA_real_, log_lik = NA_real_,
                converged = NA, iterations = NA_integer_))
  list(
    lambda     = res$lambda,
    kappa      = res$kappa,
    dispersion = if (!is.null(res$dispersion)) res$dispersion else NA_real_,
    t_eff      = res$t_eff,
    log_lik    = res$log_likelihood,
    converged  = res$convergence$converged,
    iterations = as.integer(res$convergence$iterations)
  )
}
