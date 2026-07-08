# =============================================================================
# SPLAT — Single-Cell Copy Number Calling with Overlaps (splat_v6 engine)
# =============================================================================
#
# NOTE: the public splat_sccno() wrapper is NOT defined in this file anymore.
# It lives in sccno.R, as a thin adapter that calls the internals below and
# attaches results onto the `sp` object (sp$cn_calls, sp$copy_number,
# sp$cell_meta$lambda/dispersion/log_lik) in the shape the rest of the
# package (plot_cn.R, print/summary) expects. This file's original
# splat_sccno() returned a bare list and never touched `sp` -- see the
# adapter in sccno.R for why that changed.
#
# Known gaps vs. the model this replaced: no kappa (background overlap rate)
# term, and no cn_entropy / cn_posterior_max per segment. Anything in
# plot_cn.R that reads those two fields (splat_plot_cn_uncertainty and the
# diagnostics function) will not have data to work with until/unless this
# model computes them.
#
# Functions defined here:
# --- Negative binomial model  ---
#   estimate_phi()                Moment estimator for NB dispersion (bin level).
#   optimize_c_nb()               NB c-step over all segments.
#   update_lambda_nb()            Numerical NB lambda update.  [BUG 1 FIXED]
#   grid_search_nb()              NB grid search (coordinate ascent).
#   .build_seg_data_nb()          Filtered segment aggregation for NB model.
#                                 [BUG 2, 3, 4 FIXED]
#   run_sccno_nb()                NB per-cell runner.  [BUG 2, ADAPTIVE c_max]
#
# =============================================================================
# CHANGELOG (fixes vs original)

# =============================================================================
#
# BUG 1 — update_lambda_nb: optimize() tolerance too large [ROOT CAUSE of CN=2]
#   Problem : R's default tol = .Machine$double.eps^0.25 ~ 1.22e-4.
#             Optimal lambda for G2 cells is ~1.7e-5, which is 7x smaller than
#             the tolerance. Brent's method terminates before reaching the true
#             minimum and returns lambda = 7.33e-5 for every c_vec it receives,
#             regardless of whether that vector says c=2, c=4, or c=10.
#             Consequence: all 309 cells converge to CN=2 because that is the
#             only c value that partially reconciles reads at the wrong lambda.
#   Fix     : Optimise on log scale. This maps the 8-order-of-magnitude search
#             interval to a uniform width (~18 units) so that the true minimum
#             is never cramped against a boundary regardless of its magnitude.
#             `exp(optimize(f(log(lam)), interval=log(c(1e-8,1e-1)), tol=1e-10))`
#
# BUG 2 — Segment name lookup: integer position instead of cell ID
#   Problem : `names(sp$segments)[cell_idx]` indexes by integer position into
#             the 295-name segment list. Because 14 cells lack segments (they are
#             absent from sp$segments), the list is shorter than sp$cell_meta.
#             After the first gap (cell 68), every subsequent cell silently
#             receives a different cell's segments. Cells 296-309 return NA
#             and crash.
#   Fix     : `sp$cell_meta$cell_id[cell_idx]` — name-based lookup, then
#             `sp$segments[[nm]]` with an explicit NULL check to skip the 14
#             cells that have no segments.
#   Affected: .build_seg_data_nb, run_sccno_nb (both had the same error).
#
# BUG 3 — IQR filter is global across all bins, not per-segment
#   Problem : IQR was computed over all ~2700 use_bin bins simultaneously,
#             then used to flag outlier bins in every segment. Bins that belong
#             to high-CN segments appear as outliers relative to the genome-wide
#             mean and are removed before aggregation, biasing D, r, and h for
#             those segments.
#   Fix     : Compute IQR per segment, using only the bins within that segment.
#             Requires >= 4 bins for a meaningful IQR; fewer bins skip the filter.
#
# BUG 4 — sex parameter not in function signatures
#   Problem : splat_sccno(sex="male") throws "unused argument" or is silently
#             ignored. No sex-aware constraints were applied anywhere.
#   Fix     : Added sex parameter to splat_sccno(), run_sccno_nb(),
#             .build_seg_data_nb(), grid_search_nb(), and optimize_c_nb().
#             For sex="male":
#               - chrY segments are excluded from fitting (unmappable in practice).
#               - chrX copy number is capped at floor(c_max / 2): males have one
#                 X haplotype, so chrX CN is half the autosomal ploidy.
#                 (G2 example: c_max=4 autosomes -> c_max=2 for X.)
#             optimize_c_nb() accepts c_max as a per-segment integer vector,
#             enabling different caps per chromosome.
#
# ADAPTIVE c_max (chrX only) — sex-aware chrX ceiling from X/autosome read ratio
#   The user-supplied c_max is used unchanged for all autosomes.
#   For males, chrX is capped separately:
#               c_max_x = max(1L, round(c_max * x_ratio))
#             where x_ratio = mean chrX reads / mean autosome reads.
#   This is data-driven and biologically motivated: male cells have one X
#   haplotype, so chrX CN is roughly half the autosomal ploidy.
#   Capping chrX at the correct level prevents the low-lambda/high-CN basin.
#
#   NOTE: cnv_headroom (previously: c_max_cell = min(c_max, c_est + headroom))
#   has been removed. The WGD heuristic (c_heuristic) is still computed and
#   reported as a diagnostic, but no longer used to restrict the search space.
#             Minimum c_max_x = 1 for males (max(1L, ...) prevents ceiling of 0
#             on very low-coverage X while still allowing c=1).
#
# FIX 6 — estimate_phi: genome-wide variance inflated by CN heterogeneity in tumour cells
#   Problem : Method-of-moments phi over all ~2772 bins conflates genuine CN
#             variability with technical overdispersion. Tumour cells with
#             heterogeneous CN have bin-to-bin variance dominated by CN
#             differences, not noise, producing phi < 5 for 93% of SC560 cells.
#             The NB model is near-degenerate at these phi values.
#   Fix     : Estimate phi from CN-neutral bins only — bins within a band
#             around the cell's median read depth (default ±25%). These reflect
#             technical noise only. Falls back to a wider band (±50%) if fewer
#             than min_neutral_bins pass, then to fallback_phi (default 30,
#             derived from matched MPNST normal cells).
#
# FIX 7 — wgd_heuristic: high-CN segments bias c_est upward
#   Problem : The heuristic regresses h on x ∝ r²/L. Highly amplified segments
#             contribute disproportionately (x scales as r², so one amplified
#             chromosome arm can dominate the genome-wide sum). This inflates
#             beta_slope and c_est for all cells, including diploid ones.
#             In SC560 FACS-D cells the bias is ~35%: c_est ≈ 4.8 instead of 2.
#   Fix     : Run the heuristic on CN-neutral segments only (r within ±30% of
#             median segment read depth). This excludes amplifications and large
#             deletions from the regression, anchoring the estimate in the
#             copy-number-stable portion of the genome.
#
# BUG 5 — sprintf crash when min_bins=NULL or iqr_mult=NULL
#   Problem : `sprintf("min_bins=%d, IQR mult=%.1f", min_bins, iqr_mult)` crashes
#             when either argument is NULL, as the user's call passes both as NULL.
#   Fix     : Convert to character with explicit NULL handling before formatting.
#
# =============================================================================

# -----------------------------------------------------------------------------
# estimate_phi — NB dispersion from bin-level reads (method of moments)
# -----------------------------------------------------------------------------

estimate_phi <- function(r_vec) {
  # Estimate the NB dispersion parameter phi from bin-level read counts.
  #
  # NB model: r ~ NB(mu, phi)  where  Var[r] = mu + mu^2/phi
  # Method of moments: phi = mu^2 / (Var[r] - mu)
  #
  # Args:
  #   r_vec : numeric vector of raw read counts from use_bin=TRUE bins
  #
  # Returns: scalar phi > 0.
  #   Large phi -> low overdispersion (approaches Poisson as phi -> Inf).
  #   phi ~ 20 is typical for DLP+ 1Mbp bins (use_bin filtered).
  #
  # Always use BIN-LEVEL reads, not segment-level:
  #   ~2700 bins give a stable moment estimate; ~29 segments would not.

  mu  <- mean(r_vec)
  v   <- var(r_vec)
  phi <- mu^2 / (v - mu)

  if (!is.finite(phi) || phi <= 0) {
    warning("estimate_phi: variance <= mean; defaulting to phi=30.")
    phi <- 30.0
  }

  phi
}


# -----------------------------------------------------------------------------
# estimate_phi_neutral — FIX 6: phi from CN-neutral bins only
# -----------------------------------------------------------------------------

estimate_phi_neutral <- function(r_vec,
                                 neutral_band      = 0.25,
                                 min_neutral_bins  = 100L,
                                 fallback_phi      = 30.0) {
  # Estimate phi from copy-number-neutral bins only.
  #
  # Neutral bins are those whose raw read count is within neutral_band of the
  # cell's median read depth. These bins sit on copy-number-stable regions and
  # reflect only technical overdispersion, not CN variability.
  #
  # Args:
  #   r_vec            : raw read counts for all use_bin=TRUE bins
  #   neutral_band     : fractional deviation from median to accept as neutral
  #                      (default 0.25 = within ±25% of median)
  #   min_neutral_bins : minimum neutral bins needed for a reliable estimate.
  #                      If the tight band yields fewer, widen to 0.5 before
  #                      falling back to fallback_phi.
  #   fallback_phi     : value returned when no reliable estimate is possible.
  #                      Default 30 is derived from matched MPNST normal cells
  #                      (phi range 30.5–34.6 across 10 cells).
  #
  # Returns: scalar phi > 0.

  r_vec  <- r_vec[r_vec > 0 & is.finite(r_vec)]
  med_r  <- median(r_vec)
  if (med_r <= 0 || !is.finite(med_r)) return(fallback_phi)

  select_neutral <- function(band) {
    abs(r_vec - med_r) / med_r <= band
  }

  neutral <- select_neutral(neutral_band)

  # Widen band if not enough bins
  if (sum(neutral) < min_neutral_bins)
    neutral <- select_neutral(0.50)

  if (sum(neutral) < min_neutral_bins)
    return(fallback_phi)

  r_neu <- r_vec[neutral]
  mu    <- mean(r_neu)
  v     <- var(r_neu)
  phi   <- mu^2 / (v - mu)

  if (!is.finite(phi) || phi <= 0) return(fallback_phi)
  phi
}


# -----------------------------------------------------------------------------
# optimize_c_nb — NB c-step
# -----------------------------------------------------------------------------

optimize_c_nb <- function(r_vec, h_vec, lam, L_vec, t_vec, phi,
                          c_max  = 10L,
                          gamma  = 1.0) {
  # For each segment, find best c in [0, c_max_seg] under the NB+Poisson model.
  #
  # Read model  : r ~ NB(mu = lambda*c*L, phi)
  # Overlap model: h ~ Pois(beta = lambda^2 * c*(c-1) * L * t_eff)   c >= 2
  #
  # Args:
  #   c_max : integer scalar OR integer vector of length s.
  #           Pass a vector to apply different copy number ceilings per segment
  #           (used for sex-aware calling: male chrX gets a lower cap than
  #           autosomes).

  s <- length(r_vec)

  # BUG 4 FIX: support per-segment c_max
  if (length(c_max) == 1L) {
    c_max_vec <- rep(as.integer(c_max), s)
  } else {
    stopifnot(length(c_max) == s)
    c_max_vec <- as.integer(c_max)
  }

  best_c  <- integer(s)
  best_ll <- rep(-Inf, s)

  for (c in 0:max(c_max_vec)) {

    # Only evaluate for segments whose ceiling allows this c
    eligible <- c <= c_max_vec
    if (!any(eligible)) next

    mu <- lam * c * L_vec

    # NB read log-likelihood
    ll_r <- lgamma(r_vec + phi) - lgamma(phi) - lgamma(r_vec + 1L) +
      phi * log(phi / (phi + mu)) +
      r_vec * log(ifelse(mu == 0, 1e-300, mu / (phi + mu)))
    ll_r[!is.finite(ll_r)] <- -1e300

    # Poisson overlap log-likelihood
    if (c >= 2L) {
      beta <- gamma * lam^2 * c * (c - 1L) * L_vec * t_vec
      ll_h <- ifelse(h_vec > 0,
                     h_vec * log(ifelse(beta == 0, 1e-300, beta)) -
                       beta - lgamma(h_vec + 1L),
                     -beta)
      ll_h[!is.finite(ll_h)] <- -1e300

    } else if (c == 0L) {
      # c = 0 (deleted): observing ANY overlaps is physically impossible.
      # Penalise with -1e6 to prevent deletion calls on segments with h > 0.
      ll_h <- ifelse(h_vec == 0, 0.0, -1e6)

    } else {
      # c = 1 (haploid): the model gives beta = lambda^2 * 1*0 * D * t = 0.
      # A haploid segment cannot produce cross-fragment overlaps in the model.
      # However, small h > 0 is routinely observed in genuinely haploid regions
      # (e.g. chrX in male G1 cells) due to mapping artefacts and pseudoautosomal
      # reads.  Using -1e6 here makes c = 1 unreachable for ANY segment with
      # h > 0, which forces chrX in male cells to c >= 2.  At the correct diploid
      # lambda this produces a catastrophic overlap mismatch on the chrX segment
      # (~-1956 nats) that drives the whole-cell ploidy call to the wrong basin.
      #
      # Fix: model background overlaps at c = 1 with a rate equal to C1_BG_FRAC
      # of the diploid (c = 2) overlap rate.  This is self-regulating:
      #   - Truly haploid segments (small h, e.g. chrX with h ~ 165): mild
      #     penalty (~-5 nats), allowing c = 1 to win when reads also favour it.
      #   - Diploid segments with large h (e.g. ~2000): very large penalty
      #     (~-4000 nats), preventing spurious c = 1 calls.
      #   - Tetraploid chrX at c = 2 (h ~ 700): large penalty (~-1380 nats)
      #     from the c = 1 background, so c = 2 is still correctly preferred.
      # The approach requires NO prior knowledge of ploidy or chromosome identity
      # and generalises across datasets.
      C1_BG_FRAC <- 0.10          # background = 10 % of diploid overlap rate
      beta_bg    <- C1_BG_FRAC * gamma * lam^2 * 2.0 * L_vec * t_vec
      ll_h <- ifelse(h_vec > 0,
                     h_vec * log(pmax(beta_bg, 1e-300)) -
                       beta_bg - lgamma(h_vec + 1L),
                     -beta_bg)
      ll_h[!is.finite(ll_h)] <- -1e300
    }

    ll      <- ll_r + ll_h
    improve <- eligible & ll > best_ll & is.finite(ll)
    best_c[improve]  <- c
    best_ll[improve] <- ll[improve]
  }

  list(c_vec = best_c, total_ll = sum(best_ll))
}


# -----------------------------------------------------------------------------
# update_lambda_nb — numerical NB lambda update
# -----------------------------------------------------------------------------

update_lambda_nb <- function(r_vec, h_vec, c_vec, L_vec, t_vec, phi,
                             gamma = 1.0) {
  # Numerically maximise the joint NB+Poisson log-likelihood over lambda
  # for fixed copy number profile c_vec.
  #
  # BUG 1 FIX: Optimise on log scale.
  #
  # Problem with direct optimisation:
  #   R's default tol = .Machine$double.eps^0.25 ~ 1.22e-4. For G2 cells the
  #   optimal lambda is ~1.7e-5, which is 7x smaller than the tolerance. Brent's
  #   method terminates before it resolves the minimum, returning a wrong value
  #   (~7.33e-5) regardless of c_vec. This collapses all CN calls to 2.
  #
  # Fix — log-scale optimisation:
  #   Substitute lam = exp(u). The search interval log(c(1e-8, 1e-1)) spans
  #   ~18 units uniformly regardless of the magnitude of the optimum. The
  #   tolerance tol=1e-10 on u translates to sub-ppm accuracy on lam.

  obj <- function(u) {
    lam  <- exp(u)
    mu   <- lam * c_vec * L_vec
    ll_r <- sum(
      phi * log(phi / (phi + mu)) +
        r_vec * log(ifelse(mu == 0, 1e-300, mu / (phi + mu)))
    )
    idx2 <- c_vec >= 2L
    if (any(idx2)) {
      beta <- gamma * lam^2 * c_vec[idx2] * (c_vec[idx2] - 1L) *
        L_vec[idx2] * t_vec[idx2]
      ll_h <- sum(
        h_vec[idx2] * log(ifelse(beta == 0, 1e-300, beta)) - beta
      )
    } else {
      ll_h <- 0.0
    }
    -(ll_r + ll_h)
  }

  u_opt <- optimize(obj, interval = log(c(1e-8, 1e-1)), tol = 1e-10)$minimum
  exp(u_opt)
}


# -----------------------------------------------------------------------------
# grid_search_nb — NB coordinate ascent with grid initialisation
# -----------------------------------------------------------------------------

grid_search_nb <- function(r_vec, h_vec, L_vec, t_vec, phi,
                           c_max    = 10L,
                           max_iter = 50L,
                           delta    = 1e-2,
                           gamma    = 1.0) {
  # Grid search over lambda initialisations under the NB+Poisson model.
  # For each init, run coordinate ascent (c-step then lambda-step); keep best.
  #
  # Lambda grid: log-spaced 100-point grid from 1e-6 to 1e-1.
  # Lambda update: numerical on log scale (update_lambda_nb).
  # Convergence: |LL_new - LL| < delta.
  #
  # c_max: forwarded to optimize_c_nb; may be a scalar or per-segment vector
  #        (see optimize_c_nb for sex-aware per-segment ceilings).

  lam_grid <- 10^seq(-6, -1, length.out = 100L)

  best_ll  <- -Inf
  best_c   <- NULL
  best_lam <- NULL

  for (lam_init in lam_grid) {
    lam   <- lam_init
    res   <- optimize_c_nb(r_vec, h_vec, lam, L_vec, t_vec, phi, c_max, gamma)
    c_vec <- res$c_vec
    ll    <- res$total_ll

    for (it in seq_len(max_iter)) {
      lam_new <- update_lambda_nb(r_vec, h_vec, c_vec, L_vec, t_vec, phi)
      if (!is.finite(lam_new) || lam_new <= 0) break
      res_new <- optimize_c_nb(r_vec, h_vec, lam_new, L_vec, t_vec, phi, c_max, gamma)
      ll_new  <- res_new$total_ll
      if (abs(ll_new - ll) < delta) {
        lam <- lam_new; c_vec <- res_new$c_vec; ll <- ll_new
        break
      }
      lam <- lam_new; c_vec <- res_new$c_vec; ll <- ll_new
    }

    if (ll > best_ll) {
      best_ll  <- ll
      best_c   <- c_vec
      best_lam <- lam
    }
  }

  list(c_vec = best_c, lambda = best_lam, ll = best_ll)
}


# -----------------------------------------------------------------------------
# run_sccno — per-cell coordinate ascent (Poisson model, unchanged)
# -----------------------------------------------------------------------------

run_sccno <- function(reads, overlaps, l, t, c_max = 10L) {
  fit   <- grid_search_splat(reads, overlaps, l, t, c_max = c_max)
  c_vec <- fit$c_vec

  cn_tab  <- tabulate(c_vec + 1L, nbins = c_max + 1L)
  mode_cn <- which.max(cn_tab) - 1L
  heur    <- wgd_heuristic(reads, overlaps, l, t)

  list(
    lambda      = fit$lambda,
    c_vec       = c_vec,
    ll          = fit$ll,
    mean_cn     = mean(c_vec),
    median_cn   = median(c_vec),
    mode_cn     = mode_cn,
    beta_slope  = heur$beta_slope,
    c_heuristic = heur$c_est,
    iters       = fit$best_iters
  )
}


# -----------------------------------------------------------------------------
# .compute_segment_t — aggregate bin t_eff to segment level (unchanged)
# -----------------------------------------------------------------------------

.compute_segment_t <- function(sp, cell_idx, cell_seg, method, global_t) {
  cell_fallback <- sp$cell_meta$median_fragment_length[cell_idx]
  seg_ids_cell  <- sp$segment_id[, cell_idx]
  t_bins_all    <- sp$t_eff[, cell_idx]
  r_bins_all    <- sp$reads[, cell_idx]

  n_segs <- length(cell_seg$r_seg)
  t_seg  <- numeric(n_segs)

  for (s in seq_len(n_segs)) {
    seg_id_val <- cell_seg$segment_id[s]
    bin_mask   <- !is.na(seg_ids_cell) & seg_ids_cell == seg_id_val
    t_bins     <- t_bins_all[bin_mask]

    if (all(is.na(t_bins))) {
      t_seg[s] <- if (!is.na(cell_fallback)) cell_fallback else global_t
      next
    }

    t_seg[s] <- switch(method,

      cell = {
        if (!is.na(cell_fallback)) cell_fallback else mean(t_bins, na.rm = TRUE)
      },

      bin_mean = {
        mean(t_bins, na.rm = TRUE)
      },

      read_weighted = {
        r_bins <- r_bins_all[bin_mask]
        valid  <- !is.na(t_bins)
        denom  <- sum(r_bins[valid])
        if (denom == 0) mean(t_bins, na.rm = TRUE)
        else sum(t_bins[valid] * r_bins[valid]) / denom
      }
    )
  }

  t_seg
}


# -----------------------------------------------------------------------------
# .build_seg_data_nb — filtered segment aggregation for NB model
# -----------------------------------------------------------------------------

.build_seg_data_nb <- function(sp, cell_idx,
                               min_bins = 50L,
                               iqr_mult = 2.0,
                               sex      = NULL,
                               t_stat   = c("t_eff", "mean_fragment_length")) {
  t_stat <- match.arg(t_stat)
  # Aggregate bin-level data to segments with quality filters.
  #
  # Args:
  #   sp        : splat object
  #   cell_idx  : integer index into sp$cell_meta
  #   min_bins  : minimum usable bins per segment after IQR filtering.
  #               NULL disables this filter.
  #   iqr_mult  : IQR multiplier for per-bin outlier removal (per segment).
  #               NULL disables. Requires >= 4 bins for a reliable IQR.
  #   sex       : "male" | "female" | NULL.
  #               "male" -> chrY segments excluded from fitting.
  #               Per-segment c_max is NOT set here; it is computed in
  #               run_sccno_nb after the WGD heuristic runs.
  #
  # Returns a named list:
  #   fit  — data for segments entering the fit:
  #     r, h, D, t, chrom, segment_id, n
  #     (chrom is returned so run_sccno_nb can assign per-segment c_max)
  #   seg_table — all segments with use/filter annotations.
  #
  # Key fixes vs original:
  #   BUG 2: segment name looked up by cell ID, not integer position.
  #   BUG 3: IQR filter applied per-segment, not globally.
  #   BUG 4: sex-aware chrY exclusion (X cap handled in run_sccno_nb).

  # BUG 2 FIX: look up by cell name, not integer position in segment list
  nm   <- sp$cell_meta$cell_id[cell_idx]
  meta <- sp$segments[[nm]]

  # Return NULL early for cells without segments
  if (is.null(meta)) return(NULL)

  seg_ids <- meta$segment_id
  ub      <- sp$bin_coords$use_bin
  binsize <- as.numeric(sp$params$binsize)

  segs_col <- sp$segment_id[ub, cell_idx]
  r_bins   <- as.numeric(sp$reads[ub, cell_idx])
  h_bins   <- as.numeric(sp$overlaps[ub, cell_idx])
  t_mat    <- if (t_stat == "t_eff") sp$t_eff else sp$mean_fragment_length
  tv_bins  <- as.numeric(t_mat[ub, cell_idx])
  tv_bins[is.na(tv_bins)] <- mean(tv_bins, na.rm = TRUE)

  n_segs <- length(seg_ids)

  use_seg       <- logical(n_segs)
  filter_reason <- character(n_segs)
  n_bins_used   <- integer(n_segs)
  r_used        <- rep(NA_real_, n_segs)
  h_used        <- rep(NA_real_, n_segs)
  D_used        <- rep(NA_real_, n_segs)
  t_seg_out     <- rep(NA_real_, n_segs)

  fit_r <- fit_h <- fit_D <- fit_t <- numeric(0L)
  fit_nbins <- integer(0L)          # FIX 8: n_bins per segment for phi scaling
  fit_ids   <- integer(0L)
  fit_chrom <- character(0L)

  for (s in seq_len(n_segs)) {
    sid <- seg_ids[s]
    chr <- meta$chrom[s]

    # BUG 4 FIX: exclude chrY for males (unmappable in practice)
    if (!is.null(sex) && tolower(sex) == "male" && chr == "chrY") {
      use_seg[s]       <- FALSE
      filter_reason[s] <- "chrY_male"
      next
    }

    n_total <- meta$num_bins[s]

    # Min-bins pre-check (before IQR, based on total bins in segment)
    if (!is.null(min_bins) && n_total < min_bins) {
      use_seg[s]       <- FALSE
      filter_reason[s] <- "min_bins"
      next
    }

    # Get all use_bin bins belonging to this segment
    mask_seg <- !is.na(segs_col) & segs_col == sid

    # BUG 3 FIX: per-segment IQR filter (original computed IQR globally)
    if (!is.null(iqr_mult) && sum(mask_seg) >= 4L) {
      r_b_all <- r_bins[mask_seg]
      h_b_all <- h_bins[mask_seg]
      r_iqr   <- IQR(r_b_all)
      h_iqr   <- IQR(h_b_all)
      bin_ok  <- abs(r_b_all - mean(r_b_all)) <= iqr_mult * r_iqr &
                 abs(h_b_all - mean(h_b_all)) <= iqr_mult * h_iqr
    } else {
      bin_ok <- rep(TRUE, sum(mask_seg))
    }

    n_ok <- sum(bin_ok)
    n_bins_used[s] <- n_ok

    # Min-bins post-IQR check
    if (!is.null(min_bins) && n_ok < min_bins) {
      use_seg[s]       <- FALSE
      filter_reason[s] <- "iqr_outlier"
      next
    }

    r_b  <- r_bins[mask_seg][bin_ok]
    h_b  <- h_bins[mask_seg][bin_ok]
    tv_b <- tv_bins[mask_seg][bin_ok]

    r_agg <- sum(r_b)
    h_agg <- sum(h_b)
    D_agg <- n_ok * binsize
    t_agg <- if (r_agg > 0) sum(tv_b * r_b) / r_agg else mean(tv_b, na.rm = TRUE)

    use_seg[s]       <- TRUE
    filter_reason[s] <- NA_character_
    r_used[s]        <- r_agg
    h_used[s]        <- h_agg
    D_used[s]        <- D_agg
    t_seg_out[s]     <- t_agg

    fit_r     <- c(fit_r,     r_agg)
    fit_h     <- c(fit_h,     h_agg)
    fit_D     <- c(fit_D,     D_agg)
    fit_t     <- c(fit_t,     t_agg)
    fit_nbins <- c(fit_nbins, n_ok)   # FIX 8
    fit_ids   <- c(fit_ids,   sid)
    fit_chrom <- c(fit_chrom, chr)
  }

  seg_table <- data.frame(
    segment_id    = seg_ids,
    chrom         = meta$chrom,
    use_seg       = use_seg,
    filter_reason = filter_reason,
    n_bins_total  = meta$num_bins,
    n_bins_used   = n_bins_used,
    r_used        = r_used,
    h_used        = h_used,
    D_used        = D_used,
    t_seg         = t_seg_out,
    stringsAsFactors = FALSE
  )

  list(
    fit = list(
      r          = fit_r,
      h          = fit_h,
      D          = fit_D,
      t          = fit_t,
      n_bins     = fit_nbins,         # FIX 8: bins per segment for phi scaling
      chrom      = fit_chrom,   # needed by run_sccno_nb to assign c_max per segment
      segment_id = fit_ids,
      n          = length(fit_r)
    ),
    seg_table = seg_table
  )
}


# -----------------------------------------------------------------------------
# run_sccno_nb — per-cell NB+Poisson coordinate ascent
# -----------------------------------------------------------------------------

run_sccno_nb <- function(sp, cell_idx, phi,
                         min_bins      = 50L,
                         iqr_mult      = 2.0,
                         c_max         = 10L,
                         sex           = NULL,
                         phi_min       = 5.0,
                         t_stat        = c("t_eff", "mean_fragment_length"),
                         gamma         = 1.0) {
  t_stat <- match.arg(t_stat)
  # Run NB+Poisson coordinate ascent for a single cell.
  #
  # Args:
  #   sp       : splat object
  #   cell_idx : integer index into sp$cell_meta
  #   phi      : NB dispersion scalar, from estimate_phi_neutral()
  #   min_bins : passed to .build_seg_data_nb
  #   iqr_mult : passed to .build_seg_data_nb
  #   c_max    : hard ceiling on copy number for all autosomes. Applied
  #              uniformly. No adaptive shrinkage from the WGD heuristic.
  #   sex      : "male" | "female" | NULL
  #   phi_min  : cells with phi < phi_min are flagged low_quality=TRUE.
  #              Model still runs; results unreliable.
  #
  # c_max handling:
  #   Autosomes : user-supplied c_max applied uniformly.
  #   chrX (male): max(1L, round(c_max * x_ratio)), where
  #                x_ratio = mean(chrX reads) / mean(autosome reads).
  #   chrY (male): excluded (near-zero mappability).
  #   c_heuristic is reported as a diagnostic only; does not affect search space.

  nm <- sp$cell_meta$cell_id[cell_idx]

  bd    <- .build_seg_data_nb(sp, cell_idx,
                               min_bins = min_bins,
                               iqr_mult = iqr_mult,
                               sex      = sex,
                               t_stat   = t_stat)

  # --- QC flag: phi below threshold means degenerate NB fit ---
  low_quality <- phi < phi_min

  # Shared empty return for cells with no usable data
  empty_return <- function(n_total = 0L) {
    list(
      segments     = data.frame(),
      lambda       = NA_real_,
      ll           = NA_real_,
      phi          = phi,
      low_quality  = low_quality,
      mean_cn      = NA_real_,
      median_cn    = NA_real_,
      mode_cn      = NA_integer_,
      beta_slope   = NA_real_,
      c_heuristic  = NA_real_,
      c_max_used   = NA_integer_,
      n_segs_used  = 0L,
      n_segs_total = n_total
    )
  }

  if (is.null(bd)) return(empty_return(0L))

  fit_d <- bd$fit
  stbl  <- bd$seg_table

  if (fit_d$n == 0L) {
    meta   <- sp$segments[[nm]]
    seg_df <- if (is.null(meta)) {
      data.frame()
    } else {
      df <- merge(as.data.frame(meta, stringsAsFactors = FALSE),
                  stbl, by = c("segment_id", "chrom"), sort = FALSE)
      df$copy_number <- NA_integer_
      df
    }
    res <- empty_return(nrow(stbl))
    res$segments <- seg_df
    return(res)
  }

  # --- WGD heuristic: diagnostic only (FIX 7: neutral segments) ---
  # c_heuristic and beta_slope are reported in output but do not restrict
  # the search space. c_max is applied uniformly to all autosomal segments.
  heur      <- wgd_heuristic_neutral(fit_d$r, fit_d$h, fit_d$D, fit_d$t)
  c_est_raw <- heur$c_est
  c_max_cell <- as.integer(c_max)

  # --- chrX ceiling for males from X/autosome read ratio ---
  if (!is.null(sex) && tolower(sex) == "male") {
    ub        <- sp$bin_coords$use_bin
    chroms_ub <- sp$bin_coords$chrom[ub]
    r_cell    <- as.numeric(sp$reads[ub, cell_idx])

    mean_x_r    <- mean(r_cell[chroms_ub == "chrX"], na.rm = TRUE)
    mean_auto_r <- mean(r_cell[!chroms_ub %in% c("chrX", "chrY")], na.rm = TRUE)

    x_ratio <- if (is.finite(mean_auto_r) && mean_auto_r > 0) {
      mean_x_r / mean_auto_r
    } else {
      0.5   # fallback: biologically expected for male
    }

    # chrX ceiling scales c_max by the observed X/autosome read ratio.
    # max(1L, ...) prevents ceiling of 0 on very low-coverage X.
    c_max_x_cell <- max(1L, round(c_max_cell * x_ratio))
  } else {
    c_max_x_cell <- c_max_cell
  }

  # --- build per-segment c_max vector ---
  c_max_seg <- ifelse(fit_d$chrom == "chrX", c_max_x_cell, c_max_cell)

  # --- FIX 8: per-segment phi scaling -----------------------------------
  # phi was estimated from ~2700 individual bins (bin-level NB).
  # The segment-level NB sums n_bins independent observations, giving
  #   Var[r_seg] = n_bins * mu_bin + n_bins * mu_bin^2 / phi_bin
  # which corresponds to phi_seg = n_bins * phi_bin.
  # Without this scaling phi is 100x too small at segment level,
  # making the NB reads term nearly flat and letting miscalibrated
  # gamma dominate the c-step.
  phi_seg <- pmax(fit_d$n_bins * phi, phi)   # floor at phi (single-bin segments)

  # --- Coordinate ascent ---
  fit <- grid_search_nb(
    fit_d$r, fit_d$h, fit_d$D, fit_d$t, phi_seg,
    c_max    = as.integer(c_max_seg),
    max_iter = 50L,
    delta    = 1e-2,
    gamma    = gamma
  )

  # Map CN back to all segments
  cn_map                         <- setNames(fit$c_vec, as.character(fit_d$segment_id))
  stbl$copy_number               <- NA_integer_
  used_ids                       <- as.character(stbl$segment_id[stbl$use_seg])
  stbl$copy_number[stbl$use_seg] <- as.integer(cn_map[used_ids])

  meta   <- sp$segments[[nm]]
  seg_df <- as.data.frame(meta, stringsAsFactors = FALSE)
  seg_df <- merge(seg_df, stbl, by = c("segment_id", "chrom"), sort = FALSE)

  cn_used <- fit$c_vec
  cn_tab  <- tabulate(cn_used + 1L, nbins = c_max_cell + 1L)
  mode_cn <- which.max(cn_tab) - 1L

  list(
    segments     = seg_df,
    lambda       = fit$lambda,
    ll           = fit$ll,
    phi          = phi,
    low_quality  = low_quality,
    mean_cn      = mean(cn_used),
    median_cn    = median(cn_used),
    mode_cn      = mode_cn,
    beta_slope   = heur$beta_slope,
    c_heuristic  = c_est_raw,
    c_max_used   = c_max_cell,
    n_segs_used  = fit_d$n,
    n_segs_total = nrow(stbl)
  )
}


# -----------------------------------------------------------------------------
# estimate_gamma_joint — FIX 8: joint gamma from multiple known-ploidy groups
# -----------------------------------------------------------------------------

estimate_gamma_joint <- function(sp, cal_list,
                                 min_bins = 10L,
                                 iqr_mult = NULL,
                                 sex      = NULL) {
  # Estimate a single gamma from multiple calibration groups simultaneously.
  #
  # Pooling groups avoids the systematic bias that arises when gamma is
  # estimated from one cell type (e.g., G1 only) and applied to another
  # (e.g., G2), where it can be wrong by 15-20% and create false overlap
  # optima at intermediate copy numbers.
  #
  # gamma = sum_{groups, cells, segs} h_seg /
  #         sum_{groups, cells, segs} (lambda_cell^2 * c*(c-1) * D * t)
  #
  # lambda_cell = sum(r_seg) / (known_c * sum(D_seg)) per cell.
  #
  # Args:
  #   sp       : splat object
  #   cal_list : list of named lists, each with:
  #                $idx — integer vector of cell indices for this group
  #                $c   — scalar integer, known copy number for this group
  #   min_bins, iqr_mult, sex : forwarded to .build_seg_data_nb
  #
  # Returns: scalar gamma > 0.
  #
  # Example (PEO1, pool G1 c=3 and G2 c=6):
  #   gamma <- estimate_gamma_joint(sp, list(
  #     list(idx = g1_idx, c = 3L),
  #     list(idx = g2_idx, c = 6L)
  #   ))

  h_total    <- 0.0
  beta_total <- 0.0

  for (grp in cal_list) {
    idx_vec <- grp$idx
    known_c <- as.integer(grp$c)
    stopifnot(known_c >= 2L)

    for (ci in idx_vec) {
      bd <- .build_seg_data_nb(sp, ci,
                               min_bins = min_bins,
                               iqr_mult = iqr_mult,
                               sex      = sex)
      if (is.null(bd) || bd$fit$n == 0L) next

      r <- bd$fit$r; h <- bd$fit$h
      D <- bd$fit$D; t <- bd$fit$t
      ok <- r > 0 & is.finite(t) & t > 0 & D > 0
      if (!any(ok)) next

      # Cell-level optimal lambda at the known copy number
      lam  <- sum(r[ok]) / (known_c * sum(D[ok]))
      beta <- lam^2 * known_c * (known_c - 1L) * D[ok] * t[ok]

      h_total    <- h_total    + sum(h[ok])
      beta_total <- beta_total + sum(beta)
    }
  }

  if (beta_total == 0)
    stop("estimate_gamma_joint: no valid calibration segments found.")

  h_total / beta_total
}


# -----------------------------------------------------------------------------
# splat_sccno — user-facing wrapper
# -----------------------------------------------------------------------------



# -----------------------------------------------------------------------------
# grid_search_splat (Poisson model, unchanged)
# -----------------------------------------------------------------------------

grid_search_splat <- function(r_vec, h_vec, L_vec, t_vec, c_max = 10L,
                              max_iter = 50L, delta = 1e-2) {
  lam_grid <- 10^seq(-6, -1, length.out = 100L)

  best_ll    <- -Inf
  best_c     <- NULL
  best_lam   <- NULL
  best_iters <- 0L

  for (lam_init in lam_grid) {
    lam   <- lam_init
    res   <- optimize_c_vectorized(r_vec, h_vec, lam, L_vec, t_vec, c_max)
    c_vec <- res$c_vec
    ll    <- res$total_ll
    iters_done <- 0L

    for (it in seq_len(max_iter)) {
      lam_new <- update_lambda(r_vec, h_vec, c_vec, L_vec, t_vec)
      res_new <- optimize_c_vectorized(r_vec, h_vec, lam_new, L_vec, t_vec, c_max)
      ll_new  <- res_new$total_ll
      iters_done <- it

      if (abs(ll_new - ll) < delta) {
        lam <- lam_new; c_vec <- res_new$c_vec; ll <- ll_new
        break
      }
      lam <- lam_new; c_vec <- res_new$c_vec; ll <- ll_new
    }

    if (ll > best_ll) {
      best_ll    <- ll
      best_c     <- c_vec
      best_lam   <- lam
      best_iters <- iters_done
    }
  }

  list(c_vec = best_c, lambda = best_lam, ll = best_ll, best_iters = best_iters)
}


# -----------------------------------------------------------------------------
# wgd_heuristic (unchanged)
# -----------------------------------------------------------------------------

wgd_heuristic <- function(r_vec, h_vec, L_vec, t_vec) {
  mask <- (r_vec > 0) & is.finite(t_vec)
  r <- r_vec[mask]; h <- h_vec[mask]
  t <- t_vec[mask]; L <- L_vec[mask]

  x          <- t * r^2 / L
  beta_slope <- sum(h) / sum(x)
  c_est      <- if (beta_slope < 1) 1.0 / (1.0 - beta_slope) else Inf

  list(beta_slope = beta_slope, c_est = c_est)
}


# -----------------------------------------------------------------------------
# wgd_heuristic_neutral — FIX 7: heuristic on CN-neutral segments only
# -----------------------------------------------------------------------------

wgd_heuristic_neutral <- function(r_vec, h_vec, L_vec, t_vec,
                                   neutral_band = 0.30,
                                   min_neutral  = 3L) {
  # Run the WGD heuristic restricted to copy-number-neutral segments.
  #
  # Neutral segments are those whose aggregated read count r is within
  # neutral_band of the median segment read depth. Amplified or deleted
  # segments are excluded before computing beta_slope.
  #
  # The heuristic regresses h ~ beta * (t * r^2 / L). Because x = t*r^2/L
  # scales as r^2, one highly amplified segment can dominate the genome-wide
  # sum and inflate beta_slope (and therefore c_est) for the whole cell.
  # Restricting to neutral segments removes this bias.
  #
  # Falls back to the full genome-wide heuristic when fewer than min_neutral
  # segments pass the band filter.
  #
  # Args:
  #   r_vec, h_vec, L_vec, t_vec : segment-level vectors (used segments only)
  #   neutral_band : fractional deviation from median r to accept (default 0.30)
  #   min_neutral  : minimum neutral segments for a valid restricted estimate

  mask    <- r_vec > 0 & is.finite(t_vec)
  r_m <- r_vec[mask]; h_m <- h_vec[mask]
  L_m <- L_vec[mask]; t_m <- t_vec[mask]

  if (length(r_m) < min_neutral)
    return(wgd_heuristic(r_vec, h_vec, L_vec, t_vec))

  med_r   <- median(r_m)
  neutral <- abs(r_m - med_r) / med_r <= neutral_band

  if (sum(neutral) < min_neutral)
    return(wgd_heuristic(r_vec, h_vec, L_vec, t_vec))

  x          <- t_m[neutral] * r_m[neutral]^2 / L_m[neutral]
  beta_slope <- sum(h_m[neutral]) / sum(x)
  c_est      <- if (beta_slope < 1) 1.0 / (1.0 - beta_slope) else Inf

  list(beta_slope = beta_slope, c_est = c_est)
}
