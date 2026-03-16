################################################################################
# sccno_core.R
#
# SCCNO algorithm internals — ported from sccno_fixed_v6.R
#
# All functions are package-internal (not exported). Called by splat_sccno()
# in sccno.R.
#
# Algorithm summary (coordinate ascent):
#   1. Lambda initialization  — autosome-only mode-based + multi-ploidy test
#   2. Kappa estimation       — hierarchical: CN=1 > CN=0 > CN=2 > fallback
#   3. CN assignment          — likelihood maximization + depth-based override
#                               in early iterations (V6 fix)
#   4. Lambda update          — Newton's method with Bayesian prior anchor
#                               to prevent drift (V6 fix)
#   5. Dispersion estimation  — NegBin only, from variance-to-mean ratio
#   6. Posteriors + diagnostics
#
# Key fixes relative to earlier versions:
#   V5: Autosome-only lambda initialization using mode (not median)
#   V6: Anchored lambda optimization; stricter early-iteration CN assignment
################################################################################


# ==============================================================================
# Main single-cell inference function
# ==============================================================================

#' SCCNO: Joint copy number inference for one cell
#'
#' Runs coordinate ascent over (lambda, c_{1:s}, kappa, phi) for a single cell.
#' Called by \code{splat_sccno()} for each cell in the splat object.
#'
#' @param segments data.frame from CBS segmentation. Must contain chrom, start,
#'   end, num_bins. If r_seg / h_seg / D_seg are already present (from
#'   splat_segment), they are used directly; otherwise they are computed from
#'   df_bins.
#' @param df_bins data.frame. Bin-level data with columns chrom, start, end,
#'   read_counts, overlaps. Also used for GC/mappability features when
#'   region_specific_kappa = TRUE.
#' @param t_eff Numeric. Effective fragment overlap length in bp (= 2 * mean
#'   insert size). Must be supplied; splat_sccno() computes it per cell.
#' @param kappa Numeric or NULL. NULL = estimate from data; 0 = force to zero
#'   (no background overlap model); positive numeric = fix at that value.
#' @param gender Character or NULL. "male" uses chrX/Y as CN=1 kappa anchors.
#' @param use_negbinom Logical. TRUE = negative binomial; FALSE = Poisson.
#' @param region_specific_kappa Logical. Adjust kappa by GC/mappability?
#' @param em_refine_kappa Logical. Re-estimate kappa each iteration?
#' @param c_max Integer. Maximum copy number.
#' @param max_iter Integer. Maximum coordinate ascent iterations.
#' @param tol Numeric. Convergence tolerance on log-likelihood.
#' @param lambda_init Numeric or NULL. NULL = auto-initialize.
#' @param lambda_prior_strength Numeric in [0,1]. Bayesian prior strength on
#'   lambda. 0 = no prior; 1 = strong.
#' @param verbose Logical.
#'
#' @return A list of class c("sccno_result", "list") with components:
#'   segments (with copy_number, cn_entropy, cn_posterior_max, kappa_local),
#'   lambda, lambda_init, kappa, dispersion, t_eff, log_likelihood, model_type,
#'   convergence, model_diagnostics.
#' @noRd
.sccno_run <- function(segments,
                       df_bins,
                       t_eff,
                       kappa                 = NULL,
                       gender                = NULL,
                       use_negbinom          = TRUE,
                       region_specific_kappa = TRUE,
                       em_refine_kappa       = TRUE,
                       c_max                 = 50L,
                       max_iter              = 100L,
                       tol                   = 1e-4,
                       lambda_init           = NULL,
                       lambda_prior_strength = 0.5,
                       verbose               = FALSE) {

  # ── Input validation ────────────────────────────────────────────────────────

  required_seg_cols <- c("chrom", "start", "end", "num_bins")
  required_bin_cols <- c("chrom", "start", "end", "read_counts", "overlaps")

  missing_seg <- setdiff(required_seg_cols, names(segments))
  missing_bin <- setdiff(required_bin_cols, names(df_bins))

  if (length(missing_seg) > 0L)
    stop("segments missing columns: ", paste(missing_seg, collapse = ", "))
  if (length(missing_bin) > 0L)
    stop("df_bins missing columns: ", paste(missing_bin, collapse = ", "))

  has_gc          <- "gc_content"   %in% names(df_bins)
  has_mappability <- "mappability"  %in% names(df_bins)

  if (region_specific_kappa && !has_gc && !has_mappability) {
    if (verbose)
      message("  region_specific_kappa: no GC/mappability data, using global kappa")
    region_specific_kappa <- FALSE
  }

  # ── Segment-level counts ────────────────────────────────────────────────────

  has_r_seg <- "r_seg" %in% names(segments)
  has_h_seg <- "h_seg" %in% names(segments)
  has_D_seg <- "D_seg" %in% names(segments)

  has_gc_features  <- "gc_mean"          %in% names(segments)
  has_map_features <- "mappability_mean" %in% names(segments)

  if (has_r_seg && has_h_seg && has_D_seg) {
    # r_seg / h_seg / D_seg already present from splat_segment()
    if (region_specific_kappa && !has_gc_features && !has_map_features) {
      if (verbose)
        message("  segments missing gc_mean/mappability_mean, using global kappa")
      region_specific_kappa <- FALSE
    }
  } else {
    # Compute from df_bins
    segments <- .sccno_compute_segment_counts(
      segments, df_bins, compute_features = region_specific_kappa
    )
  }

  # ── Lambda initialization ───────────────────────────────────────────────────

  if (is.null(lambda_init)) {
    lambda_init <- .sccno_init_lambda(
      segments              = segments,
      verbose               = verbose,
      lambda_prior_strength = lambda_prior_strength
    )
  }

  lambda        <- lambda_init
  lambda_anchor <- lambda_init

  # ── Kappa initialization ────────────────────────────────────────────────────

  if (is.null(kappa)) {
    kappa_global   <- 0
    estimate_kappa <- TRUE
  } else {
    kappa_global   <- kappa     # 0 = forced zero; positive = user-supplied
    estimate_kappa <- FALSE
  }

  if (region_specific_kappa) {
    segments$kappa_local <- NA_real_
  } else {
    segments$kappa_local <- kappa_global
  }

  # ── Dispersion initialization ───────────────────────────────────────────────

  dispersion <- if (use_negbinom) NULL else Inf

  # ── Coordinate ascent ───────────────────────────────────────────────────────

  log_lik_history    <- numeric(max_iter)
  lambda_history     <- numeric(max_iter)
  kappa_history      <- numeric(max_iter)
  dispersion_history <- numeric(max_iter)

  for (iter in seq_len(max_iter)) {

    # CN update (depth-based thresholds in first 3 iterations)
    cn_update <- .sccno_update_copy_numbers(
      segments             = segments,
      lambda               = lambda,
      kappa                = kappa_global,
      t_eff                = t_eff,
      c_max                = c_max,
      use_negbinom         = use_negbinom,
      dispersion           = dispersion,
      min_reads_threshold  = 0.1,
      use_depth_thresholds = (iter <= 3L),
      lambda_anchor        = lambda_anchor
    )

    segments$copy_number <- cn_update$copy_number
    segments$cn_log_lik  <- cn_update$log_likelihoods

    # Kappa estimation
    if (estimate_kappa && (iter == 1L || em_refine_kappa)) {
      kappa_global <- .sccno_estimate_kappa(
        segments = segments,
        lambda   = lambda,
        t_eff    = t_eff,
        gender   = gender,
        iter     = iter,
        verbose  = verbose
      )
    }

    # Region-specific kappa
    if (region_specific_kappa) {
      segments$kappa_local <- .sccno_compute_region_kappa(
        segments        = segments,
        kappa_global    = kappa_global,
        has_gc          = has_gc,
        has_mappability = has_mappability
      )
    } else {
      segments$kappa_local <- kappa_global
    }

    # Dispersion estimation (NegBin, first iteration only)
    if (use_negbinom && iter == 1L) {
      dispersion <- .sccno_estimate_dispersion(
        segments = segments,
        lambda   = lambda,
        t_eff    = t_eff,
        verbose  = verbose
      )
    }

    # Lambda update
    lambda_new <- .sccno_update_lambda(
      segments      = segments,
      lambda        = lambda,
      t_eff         = t_eff,
      use_negbinom  = use_negbinom,
      dispersion    = dispersion,
      lambda_anchor = lambda_anchor,
      prior_strength = lambda_prior_strength
    )

    # Log-likelihood
    log_lik <- .sccno_log_likelihood(
      segments     = segments,
      lambda       = lambda_new,
      t_eff        = t_eff,
      use_negbinom = use_negbinom,
      dispersion   = dispersion
    )

    log_lik_history[iter]    <- log_lik
    lambda_history[iter]     <- lambda_new
    kappa_history[iter]      <- kappa_global
    dispersion_history[iter] <- if (use_negbinom && !is.null(dispersion))
                                   dispersion else Inf

    # Convergence check
    if (iter > 1L) {
      delta <- log_lik - log_lik_history[iter - 1L]
      if (verbose) {
        disp_str <- if (use_negbinom && !is.null(dispersion) && is.finite(dispersion))
          sprintf("%.2f", dispersion) else "Inf"
        message(sprintf("  iter %-4d  ll=%-14.2f  lambda=%-12.6g  phi=%-10s  delta=%.2e",
                        iter, log_lik, lambda_new, disp_str, delta))
      }
      if (abs(delta) < tol) break
    }

    lambda <- lambda_new
  }

  actual_iter <- min(iter, max_iter)

  # ── Post-processing ─────────────────────────────────────────────────────────

  segments$lambda_local <- .sccno_local_lambda(segments, t_eff)
  segments              <- .sccno_cn_posteriors(segments, lambda, t_eff, c_max,
                                                use_negbinom, dispersion)
  model_diagnostics     <- .sccno_model_diagnostics(segments, lambda,
                                                     kappa_global, t_eff,
                                                     dispersion, use_negbinom)

  # ── Return ───────────────────────────────────────────────────────────────────

  structure(
    list(
      segments       = segments,
      lambda         = lambda,
      lambda_init    = lambda_anchor,
      kappa          = kappa_global,
      dispersion     = if (use_negbinom) dispersion else NULL,
      t_eff          = t_eff,
      log_likelihood = log_lik,
      model_type     = if (use_negbinom) "negbinom" else "poisson",
      convergence    = list(
        iterations          = actual_iter,
        converged           = (iter < max_iter),
        log_lik_history     = log_lik_history[seq_len(actual_iter)],
        lambda_history      = lambda_history[seq_len(actual_iter)],
        kappa_history       = kappa_history[seq_len(actual_iter)],
        dispersion_history  = dispersion_history[seq_len(actual_iter)]
      ),
      model_diagnostics = model_diagnostics
    ),
    class = c("sccno_result", "list")
  )
}


# ==============================================================================
# Step 1: Lambda initialization
# ==============================================================================

#' Autosome-only, mode-based lambda initialization with multi-ploidy test
#' @noRd
.sccno_init_lambda <- function(segments, verbose, lambda_prior_strength) {

  # Restrict to autosomes chr1-22
  auto_idx      <- grep("^chr([1-9]|1[0-9]|2[0-2])$", segments$chrom)
  autosome_segs <- if (length(auto_idx) > 0L) segments[auto_idx, ] else {
    warning("No autosomal segments found — using all segments for lambda init.")
    segments
  }

  depths <- autosome_segs$r_seg / autosome_segs$D_seg
  depths <- depths[is.finite(depths) & depths > 0]

  if (length(depths) < 10L)
    stop("Fewer than 10 valid autosomal segments for lambda initialization.")

  # Mode via kernel density estimation (Sheather-Jones bandwidth)
  dens          <- stats::density(depths, bw = "SJ")
  diploid_depth <- dens$x[which.max(dens$y)]

  # Sanity check against 75th percentile
  q75 <- stats::quantile(depths, 0.75)
  if (diploid_depth < 0.5 * q75 || diploid_depth > 2 * q75) {
    if (verbose) message("  lambda init: mode unreliable, using 75th percentile")
    diploid_depth <- q75
  }

  # Test ploidies 1-8
  test_ploidies <- 1:8
  test_lambdas  <- diploid_depth / test_ploidies

  scores <- vapply(seq_along(test_ploidies), function(i) {
    lam      <- test_lambdas[i]
    test_cns <- pmin(pmax(0L, round(autosome_segs$r_seg / (lam * autosome_segs$D_seg))), 15L)
    mu_vals  <- pmax(lam * test_cns * autosome_segs$D_seg, 1)
    ll       <- sum(stats::dpois(autosome_segs$r_seg, lambda = mu_vals, log = TRUE))
    recomp   <- mean(autosome_segs$r_seg /
                       (pmax(test_cns, 0.5) * autosome_segs$D_seg), na.rm = TRUE)
    ll - abs(log(recomp / lam))
  }, numeric(1L))

  best        <- which.max(scores)
  lambda_init <- test_lambdas[best]

  if (verbose) {
    message(sprintf("  lambda init: ploidy=%d  lambda=%.4g  (mode depth=%.4g)",
                    test_ploidies[best], lambda_init, diploid_depth))
  }

  lambda_init
}


# ==============================================================================
# Step 2: Kappa estimation
# ==============================================================================

#' Hierarchical kappa estimation: CN=1 > CN=0 > CN=2 > fallback
#' @noRd
.sccno_estimate_kappa <- function(segments, lambda, t_eff, gender, iter, verbose) {

  kappa_global <- NA_real_

  # ── Priority 1: CN=1 segments ──────────────────────────────────────────────
  cn1 <- segments[!is.na(segments$copy_number) & segments$copy_number == 1L, ]

  if (nrow(cn1) >= 5L) {
    ratio       <- cn1$r_seg / (lambda * cn1$D_seg)
    reliable    <- cn1[is.finite(ratio) & ratio > 0.5 & ratio < 2.0, ]
    use_segs    <- if (nrow(reliable) >= 3L) reliable else cn1
    kappa_global <- stats::median(use_segs$h_seg / use_segs$D_seg, na.rm = TRUE)

  } else {
    # ── Priority 2: CN=0 ────────────────────────────────────────────────────
    cn0 <- segments[!is.na(segments$copy_number) & segments$copy_number == 0L, ]

    if (nrow(cn0) >= 3L) {
      kappa_global <- stats::median(cn0$h_seg / cn0$D_seg, na.rm = TRUE)

    } else {
      # ── Priority 3: CN=2 (fallback) ─────────────────────────────────────
      cn2 <- segments[!is.na(segments$copy_number) & segments$copy_number == 2L, ]

      if (nrow(cn2) > 0L) {
        kappa_global <- stats::median(
          pmax(cn2$h_seg / cn2$D_seg - 2 * lambda^2 * t_eff, 0),
          na.rm = TRUE
        )
      } else {
        # ── Last resort: 5th percentile ────────────────────────────────────
        kappa_global <- stats::quantile(
          segments$h_seg / segments$D_seg, probs = 0.05, na.rm = TRUE
        )
      }
    }
  }

  # ── Male: refine with sex chromosomes ──────────────────────────────────────
  if (!is.null(gender) && gender == "male" && iter == 1L) {
    sex_segs <- segments[segments$chrom %in% c("chrX", "chrY"), ]
    if (nrow(sex_segs) >= 3L)
      kappa_global <- stats::median(sex_segs$h_seg / sex_segs$D_seg, na.rm = TRUE)
  }

  # Sanity check
  if (is.na(kappa_global) || kappa_global < 0 || kappa_global > 0.01) {
    if (verbose) message("  kappa estimate out of range, using 1e-5")
    kappa_global <- 1e-5
  }

  kappa_global
}


# ==============================================================================
# Step 3: Copy number assignment
# ==============================================================================

#' Update copy numbers via likelihood maximization + depth-based override
#' @noRd
.sccno_update_copy_numbers <- function(segments, lambda, kappa, t_eff, c_max,
                                       use_negbinom, dispersion,
                                       min_reads_threshold,
                                       use_depth_thresholds,
                                       lambda_anchor) {

  n_segs        <- nrow(segments)
  copy_numbers  <- integer(n_segs)
  ll_matrix     <- matrix(NA_real_, nrow = n_segs, ncol = c_max + 1L)

  for (i in seq_len(n_segs)) {
    seg       <- segments[i, ]
    kappa_seg <- if ("kappa_local" %in% names(seg) && !is.na(seg$kappa_local))
                   seg$kappa_local else kappa

    log_liks <- vapply(0:c_max, function(c) {
      .sccno_segment_ll(
        r            = seg$r_seg,
        h            = seg$h_seg,
        D            = seg$D_seg,
        c            = c,
        lambda       = lambda,
        kappa        = kappa_seg,
        t_eff        = t_eff,
        use_negbinom = use_negbinom,
        dispersion   = dispersion
      )
    }, numeric(1L))

    ll_matrix[i, ] <- log_liks
    best_c         <- which.max(log_liks) - 1L

    # V6: depth-based override for uncertain assignments in early iterations
    if (use_depth_thresholds && !is.null(lambda_anchor)) {
      depth_cn  <- as.integer(pmax(0, pmin(
        round(seg$r_seg / (lambda_anchor * seg$D_seg)), c_max
      )))
      sorted    <- sort(log_liks, decreasing = TRUE)
      ll_diff   <- sorted[1L] - sorted[2L]
      if (is.finite(ll_diff) && ll_diff < 2) best_c <- depth_cn
    }

    # CN=0 vs CN=1 distinction based on minimum read threshold
    if (best_c %in% c(0L, 1L)) {
      best_c <- if (seg$r_seg < min_reads_threshold * lambda * seg$D_seg) 0L else 1L
    }

    copy_numbers[i] <- best_c
  }

  list(copy_number = copy_numbers, log_likelihoods = ll_matrix)
}


# ==============================================================================
# Step 4: Lambda update
# ==============================================================================

#' Update lambda via Newton's method with Bayesian prior anchor
#' @noRd
.sccno_update_lambda <- function(segments, lambda, t_eff,
                                  use_negbinom, dispersion,
                                  lambda_anchor, prior_strength,
                                  max_iter = 20L, tol = 1e-6) {

  for (iter in seq_len(max_iter)) {

    derivs <- .sccno_lambda_derivatives(segments, lambda, t_eff,
                                        use_negbinom, dispersion)
    grad <- derivs$grad
    hess <- derivs$hess

    # Bayesian prior: lambda ~ Normal(lambda_anchor, sigma^2)
    if (!is.null(lambda_anchor) && prior_strength > 0) {
      sigma_sq   <- (lambda_anchor * 0.2 / prior_strength)^2
      grad       <- grad - (lambda - lambda_anchor) / sigma_sq
      hess       <- hess - 1 / sigma_sq
    }

    step       <- if (abs(hess) > 1e-10) -grad / hess else 0
    alpha      <- 1.0
    lambda_new <- lambda + alpha * step

    # Backtracking: keep lambda positive and within 10x current
    while (lambda_new <= 0 || lambda_new > 10 * lambda) {
      alpha      <- alpha * 0.5
      lambda_new <- lambda + alpha * step
      if (alpha < 1e-6) break
    }

    if (abs(lambda_new - lambda) < tol * lambda) return(lambda_new)
    lambda <- lambda_new
  }

  lambda
}


#' Gradient and Hessian of log-likelihood w.r.t. lambda
#' @noRd
.sccno_lambda_derivatives <- function(segments, lambda, t_eff,
                                       use_negbinom, dispersion) {
  grad <- 0
  hess <- 0

  for (i in seq_len(nrow(segments))) {
    seg   <- segments[i, ]
    c     <- seg$copy_number
    r     <- seg$r_seg
    h     <- seg$h_seg
    D     <- seg$D_seg
    kappa <- if ("kappa_local" %in% names(seg) && !is.na(seg$kappa_local))
               seg$kappa_local else 1e-6

    if (anyNA(c(r, h, D, c, kappa))) next

    a    <- c * (c - 1) * D * t_eff
    mu   <- lambda * c * D
    beta <- kappa * D + lambda^2 * a

    # Gradient — reads
    if (c > 0 && lambda > 0 && mu > 0) {
      grad <- grad + if (use_negbinom && !is.null(dispersion) && is.finite(dispersion))
        (r - mu) / (1 + mu / dispersion) * c * D
      else
        r / lambda - c * D
    }

    # Gradient — overlaps
    if (beta > 0 && a > 0) {
      grad <- grad + if (use_negbinom && !is.null(dispersion) && is.finite(dispersion))
        (h - beta) / (1 + beta / dispersion) * 2 * lambda * a
      else
        h * (2 * lambda * a) / beta - 2 * lambda * a
    }

    # Hessian — reads
    if (c > 0 && lambda > 0) hess <- hess - r / lambda^2

    # Hessian — overlaps
    if (beta > 0 && a > 0) {
      hess <- hess + h * (2 * a / beta) +
              (-h * (2 * lambda * a)^2 / beta^2) - 2 * a
    }
  }

  list(grad = grad, hess = hess)
}


# ==============================================================================
# Step 5: Dispersion estimation (NegBin)
# ==============================================================================

#' Estimate NegBin dispersion from variance-to-mean ratio
#' @noRd
.sccno_estimate_dispersion <- function(segments, lambda, t_eff, verbose) {

  est_segs <- segments[
    !is.na(segments$copy_number) & segments$copy_number %in% c(1L, 2L), ]

  if (nrow(est_segs) <= 5L) {
    if (verbose) message("  dispersion: too few CN=1/2 segments, using phi=10")
    return(10)
  }

  kl <- if ("kappa_local" %in% names(est_segs)) est_segs$kappa_local
        else rep(0, nrow(est_segs))
  kl[is.na(kl)] <- 0

  expected <- kl * est_segs$D_seg +
    est_segs$copy_number * (est_segs$copy_number - 1) *
    lambda^2 * est_segs$D_seg * t_eff

  if (stats::sd(est_segs$h_seg) == 0) return(1000)

  v2m <- stats::var(est_segs$h_seg) / mean(est_segs$h_seg)

  if (v2m > 1.1) {
    phi <- mean(expected) / (v2m - 1)
    phi <- max(1, min(phi, 1000))
    if (verbose) message(sprintf("  dispersion phi=%.2f", phi))
    return(phi)
  }

  1000   # quasi-Poisson
}


# ==============================================================================
# Segment log-likelihood
# ==============================================================================

#' Log-likelihood for a single segment (reads + overlaps)
#'
#' Core likelihood function used in CN assignment, lambda update, and
#' log-likelihood computation.
#'
#' @noRd
.sccno_segment_ll <- function(r, h, D, c, lambda, kappa, t_eff,
                               use_negbinom, dispersion) {

  if (anyNA(c(r, h, D, c, lambda, kappa, t_eff))) return(-Inf)
  if (is.null(lambda) || is.null(kappa) || is.null(t_eff)) return(-Inf)

  mu   <- lambda * c * D
  a    <- c * (c - 1) * D * t_eff
  beta <- kappa * D + lambda^2 * a

  # Reads log-likelihood
  ll_reads <- if (c > 0 && mu > 0) {
    if (use_negbinom && !is.null(dispersion) && is.finite(dispersion))
      stats::dnbinom(r, size = dispersion, mu = mu, log = TRUE)
    else
      stats::dpois(r, lambda = mu, log = TRUE)
  } else if (c == 0L) {
    if (r == 0) 0 else -Inf
  } else {
    -Inf
  }

  # Overlaps log-likelihood
  ll_overlaps <- if (beta > 0) {
    if (use_negbinom && !is.null(dispersion) && is.finite(dispersion))
      stats::dnbinom(h, size = dispersion, mu = beta, log = TRUE)
    else
      stats::dpois(h, lambda = beta, log = TRUE)
  } else {
    if (h == 0) 0 else -Inf
  }

  ll_reads + ll_overlaps
}


# ==============================================================================
# Post-processing
# ==============================================================================

#' Total log-likelihood across all segments
#' @noRd
.sccno_log_likelihood <- function(segments, lambda, t_eff,
                                   use_negbinom, dispersion) {

  ll <- 0
  for (i in seq_len(nrow(segments))) {
    seg       <- segments[i, ]
    if (anyNA(c(seg$copy_number, seg$r_seg, seg$h_seg))) next
    kappa_seg <- if ("kappa_local" %in% names(seg) && !is.na(seg$kappa_local))
                   seg$kappa_local else 0

    ll <- ll + .sccno_segment_ll(
      r            = seg$r_seg,
      h            = seg$h_seg,
      D            = seg$D_seg,
      c            = seg$copy_number,
      lambda       = lambda,
      kappa        = kappa_seg,
      t_eff        = t_eff,
      use_negbinom = use_negbinom,
      dispersion   = dispersion
    )
  }
  ll
}


#' Per-segment local lambda estimate
#' @noRd
.sccno_local_lambda <- function(segments, t_eff) {

  vapply(seq_len(nrow(segments)), function(i) {
    seg   <- segments[i, ]
    c     <- seg$copy_number
    kappa <- if ("kappa_local" %in% names(seg) && !is.na(seg$kappa_local))
               seg$kappa_local else 0

    if (is.na(c) || c == 0L) return(NA_real_)

    lr <- seg$r_seg / (c * seg$D_seg)

    if (c >= 2L) {
      h_corr <- seg$h_seg - kappa * seg$D_seg
      if (!is.na(h_corr) && h_corr > 0) {
        lo <- sqrt(h_corr / (c * (c - 1) * seg$D_seg * t_eff))
        return((lr + lo) / 2)
      }
    }
    lr
  }, numeric(1L))
}


#' Posterior probabilities over CN states and entropy
#' @noRd
.sccno_cn_posteriors <- function(segments, lambda, t_eff, c_max,
                                  use_negbinom, dispersion) {

  segments$cn_entropy       <- NA_real_
  segments$cn_posterior_max <- NA_real_

  for (i in seq_len(nrow(segments))) {
    seg       <- segments[i, ]
    kappa_seg <- if ("kappa_local" %in% names(seg) && !is.na(seg$kappa_local))
                   seg$kappa_local else 1e-6

    log_liks <- vapply(0:c_max, function(c) {
      .sccno_segment_ll(
        r            = seg$r_seg,
        h            = seg$h_seg,
        D            = seg$D_seg,
        c            = c,
        lambda       = lambda,
        kappa        = kappa_seg,
        t_eff        = t_eff,
        use_negbinom = use_negbinom,
        dispersion   = dispersion
      )
    }, numeric(1L))

    finite_lls <- log_liks[is.finite(log_liks)]
    if (length(finite_lls) == 0L) next

    posts    <- exp(log_liks - max(finite_lls))
    posts    <- posts / sum(posts)
    entropy  <- -sum(posts * log2(posts + 1e-10), na.rm = TRUE)

    segments$cn_entropy[i]       <- entropy
    segments$cn_posterior_max[i] <- max(posts)
  }

  segments
}


#' Region-specific kappa adjustment by GC and mappability
#' @noRd
.sccno_compute_region_kappa <- function(segments, kappa_global,
                                         has_gc, has_mappability) {

  vapply(seq_len(nrow(segments)), function(i) {
    seg <- segments[i, ]
    adj <- 1.0

    if (has_gc && "gc_mean" %in% names(seg) && !is.na(seg$gc_mean))
      adj <- adj * (1 + 2 * abs(seg$gc_mean - 0.5))

    if (has_mappability && "mappability_mean" %in% names(seg) &&
        !is.na(seg$mappability_mean) && seg$mappability_mean < 0.8)
      adj <- adj * (1 / (seg$mappability_mean + 0.1))

    kappa_global * max(1, min(adj, 10))
  }, numeric(1L))
}


#' Model diagnostics: R-squared for reads and overlaps, entropy summary
#' @noRd
.sccno_model_diagnostics <- function(segments, lambda, kappa, t_eff,
                                      dispersion, use_negbinom) {

  pred_r  <- lambda * segments$copy_number * segments$D_seg
  obs_r   <- segments$r_seg
  ss_tot  <- sum((obs_r - mean(obs_r, na.rm = TRUE))^2, na.rm = TRUE)
  ss_res  <- sum((obs_r - pred_r)^2, na.rm = TRUE)
  r2_r    <- if (ss_tot > 0) 1 - ss_res / ss_tot else NA_real_

  kl      <- if ("kappa_local" %in% names(segments)) segments$kappa_local
             else rep(kappa, nrow(segments))
  kl[is.na(kl)] <- kappa

  pred_h  <- kl * segments$D_seg +
             lambda^2 * segments$copy_number *
             (segments$copy_number - 1) * segments$D_seg * t_eff
  obs_h   <- segments$h_seg
  ss_tot2 <- sum((obs_h - mean(obs_h, na.rm = TRUE))^2, na.rm = TRUE)
  ss_res2 <- sum((obs_h - pred_h)^2, na.rm = TRUE)
  r2_h    <- if (ss_tot2 > 0) 1 - ss_res2 / ss_tot2 else NA_real_

  list(
    r2_reads      = r2_r,
    r2_overlaps   = r2_h,
    mean_entropy  = mean(segments$cn_entropy, na.rm = TRUE),
    n_uncertain   = sum(segments$cn_entropy > 0.5, na.rm = TRUE),
    n_segments    = nrow(segments)
  )
}


# ==============================================================================
# Segment count extraction (fallback when r_seg/h_seg/D_seg absent)
# ==============================================================================

#' Sum raw counts per segment from df_bins
#' @noRd
.sccno_compute_segment_counts <- function(segments, df_bins,
                                           compute_features = FALSE) {

  segments$r_seg <- NA_real_
  segments$h_seg <- NA_real_
  segments$D_seg <- NA_real_

  if (compute_features) {
    segments$gc_mean          <- NA_real_
    segments$mappability_mean <- NA_real_
  }

  for (i in seq_len(nrow(segments))) {
    seg  <- segments[i, ]
    mask <- df_bins$chrom == seg$chrom &
            df_bins$start >= seg$start &
            df_bins$end   <= seg$end

    bins <- df_bins[mask, ]

    if (nrow(bins) > 0L) {
      segments$r_seg[i] <- sum(bins$read_counts, na.rm = TRUE)
      segments$h_seg[i] <- sum(bins$overlaps,    na.rm = TRUE)
      segments$D_seg[i] <- sum(bins$end - bins$start, na.rm = TRUE)

      if (compute_features) {
        if ("gc_content"  %in% names(bins))
          segments$gc_mean[i]          <- mean(bins$gc_content,  na.rm = TRUE)
        if ("mappability" %in% names(bins))
          segments$mappability_mean[i] <- mean(bins$mappability, na.rm = TRUE)
      }
    } else {
      segments$r_seg[i] <- 0
      segments$h_seg[i] <- 0
      segments$D_seg[i] <- seg$end - seg$start
    }
  }

  segments
}
