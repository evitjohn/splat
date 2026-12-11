################################################################################
# R/runSplat.R -- SPLAT copy-number and DNA-content calls
#
# Model (per cell, segments s, bins b in s, bin length L):
#   reads            r_s ~ NB(lambda c_s D_s, size = phi n_s)
#   reads_model = "re": r_s | eta_s ~ NB(lambda c_s D_s exp(eta_s), size = phi n_s), eta_s ~ N(0, tau^2), eta_s
#                    integrated out per segment and state on a fixed grid. tau is the segment-scale coverage
#                    deviation that cells of known state show (splat_tau(): calibration anchors). Without it the
#                    reads term treats multi-megabase coverage waves as evidence for a finer integer ladder.
#   overlaps | reads h_s ~ Poisson(beta1 r_s + B A_s [1 - (1 - alpha)/c_s]),
#                    A_s = sum_b t_b r_b (r_b - 1)/L   (pair exposure)
#   exposure = "skew": the self (cross-copy) part of the ladder is weighted per bin,
#                    E[h_s] = beta1 r_s + B [alpha A_s + (1 - alpha)(1 - 1/c_s) sum_b A_b g(rho_b)],
#                    rho_b = rhat_b / r_b, rhat_b = lambda c_s L D_b (reads expectation, D_b = per-bin GC factor),
#                    g = rho (2 - rho) = 1 - (r - rhat)^2 / r^2, with the dispersion clean cells show anyway
#                    (NB variance rhat + rhat^2/phi0, phi0 from the anchor cells) subtracted from (r - rhat)^2 so
#                    that ordinary count noise averages out to g = 1 over a segment; the segment sum is floored
#                    at c(c-2)/(c-1)^2 A_s.
#                    Derivation: reads in excess of (or short of) the expectation sit on ONE copy and pair only
#                    with the other copies, so cross-copy pairs are (c-1)(nhat/c)(n - nhat/2) instead of
#                    C(c,2)(n/c)^2; g is that ratio. g = 1 when r_b = rhat_b, so the standard model is recovered
#                    for cells whose coverage follows the expectation.
#   alpha, B         library constants from splat_calibrate() (sp$params$calibration, one row);
#                    alpha = "cell" uses cell_meta$alpha_cell where it exists (one-X cells)
#   beta1            per cell from cell_meta$beta1_cell when process_bam() measured it,
#                    otherwise the library value from the calibration
#   phi              per cell, method of moments within segments
#
# Estimation: exact profile likelihood. The overlap term does not depend on lambda, so it is
# computed once; for each lambda on a log grid (parameterised by mean copies) the best integer
# c per segment is found exactly, and the grid maximum gives (lambda, c). No closed form, no
# coordinate ascent, no marginalisation over c.
#
# Segments = sp$segment_id from splat_segment(); a cell whose column is all NA gets whole
# chromosomes (flagged fallback_segments).
#
# Writes: sp$copy_number (bins x cells integer; masked bins NA; amplified bins round(r/(lambda L))),
# sp$cn_calls[[cell]] (segment table), cell_meta columns (lambda, phi, log_lik, ll_reads,
# ll_overlaps, dna_content = autosomal length-weighted mean copy number excluding amplified bins,
# dna_content_with_amp, n_segments, n_amp_bins, n_bad_bins, overlap_ratio, k_X,
# fallback_segments, alpha_used, alpha_source, B_used, beta1_used), sp$params$call.
################################################################################

.nb_ll <- function(r, mu, size) {
  ll <- lgamma(r + size) - lgamma(size) - lgamma(r + 1) + size * log(size / (size + mu)) + r * log(mu / (size + mu))
  zero <- mu == 0; ll[zero] <- ifelse(r[zero] == 0, 0, -Inf); ll
}
# NB marginalised over a log-normal segment effect (tau > 0): log sum_q w_q NB(r | mu exp(tau x_q), size)
.RE_X <- seq(-3.5, 3.5, length.out = 15L)
.RE_LW <- local({ w <- stats::dnorm(.RE_X, log = TRUE); w - log(sum(exp(w))) })
.nb_re_ll <- function(r, mu, size, tau) {
  out <- rep(-Inf, length(r)); zero <- mu == 0; out[zero] <- ifelse(r[zero] == 0, 0, -Inf)
  if (all(zero)) return(out)
  i <- !zero; ri <- r[i]; si <- size[i]
  M <- outer(mu[i], exp(tau * .RE_X))
  L <- si * log(si / (si + M)) + ri * log(M / (si + M))
  L <- sweep(L, 2, .RE_LW, "+"); mx <- apply(L, 1, max)
  out[i] <- lgamma(ri + si) - lgamma(si) - lgamma(ri + 1) + mx + log(rowSums(exp(L - mx)))
  out
}
.pois_ll <- function(h, beta) {
  ll <- h * log(beta) - beta - lgamma(h + 1)
  zero <- beta == 0; ll[zero] <- ifelse(h[zero] == 0, 0, -Inf); ll
}

#' Aggregate one cell's bins into segments; set amplified bins aside.
#' @noRd
.call_segdata <- function(sp, j, binsize, mask, amp_ratio) {
  bc <- sp$bin_coords; chrom <- .chrom_norm(bc$chrom)
  sid <- if (!is.null(sp$segment_id)) as.numeric(sp$segment_id[, j]) else rep(NA_real_, nrow(bc))
  fallback <- all(is.na(sid))
  if (fallback) sid <- as.numeric(factor(chrom, levels = unique(chrom)))
  r_all <- as.numeric(sp$reads[, j]); h_all <- as.numeric(sp$overlaps[, j])
  A_all <- if (!is.null(sp$pair_exposure)) as.numeric(sp$pair_exposure[, j]) else {
    tb <- as.numeric(sp$mean_fragment_length[, j]); tb[!is.finite(tb)] <- 0; tb * r_all * (r_all - 1) / binsize }
  A_all[!is.finite(A_all)] <- 0
  isx <- chrom == "chrX"
  med <- stats::median(r_all[mask & !isx])
  amp <- mask & r_all > amp_ratio * med
  bad <- h_all > 0 & A_all == 0
  ok  <- mask & !is.na(sid) & !amp & !bad
  r <- r_all[ok]; h <- h_all[ok]; A <- A_all[ok]; s <- sid[ok]; ch <- chrom[ok]
  f <- factor(s, levels = unique(s)); n <- as.numeric(tapply(r, f, length))
  # per-bin GC factor D_b (mean 1 over the fitted bins) recovered from the LOESS correction: pred_b = r_b / corrected_b
  Dg <- rep(1, length(r))
  if (!is.null(sp$reads_corrected)) {
    rc <- as.numeric(sp$reads_corrected[, j])[ok]; pred <- r / rc
    good <- is.finite(pred) & pred > 0 & r > 0
    if (sum(good) > 100) { Dg[good] <- pred[good] / mean(pred[good]); Dg[!good] <- 1 }
  }
  mu_b <- ave(r, f); n_b <- ave(r, f, FUN = length); m <- n_b > 1
  den <- sum((r[m] - mu_b[m])^2 * n_b[m] / (n_b[m] - 1) - mu_b[m])
  phi <- if (is.finite(den) && den > 0) sum(mu_b[m]^2) / den else 1e4
  seg <- data.frame(segment_id = as.numeric(levels(f)), chrom = as.character(tapply(ch, f, function(x) x[1])),
                    start = as.numeric(tapply(bc$start[ok], f, min)), end = as.numeric(tapply(bc$end[ok], f, max)),
                    n_bins = n, reads = as.numeric(tapply(r, f, sum)), overlaps = as.numeric(tapply(h, f, sum)),
                    pair_exposure = as.numeric(tapply(A, f, sum)), amplified = FALSE, stringsAsFactors = FALSE)
  amp_rows <- NULL
  if (any(amp)) amp_rows <- data.frame(segment_id = NA_real_, chrom = chrom[amp], start = bc$start[amp], end = bc$end[amp],
      n_bins = 1, reads = r_all[amp], overlaps = h_all[amp], pair_exposure = A_all[amp], amplified = TRUE, stringsAsFactors = FALSE)
  x <- mask & isx & !amp & !bad
  list(seg = seg, amp = amp_rows, D = n * binsize, phi = phi, fallback = fallback, ok = ok, amp_idx = which(amp), sid = sid,
       k_X = sum(h_all[x]) / sum(A_all[x]), n_bad = sum(bad & mask), med_depth = med,
       bin = list(r = r, A = A, Dg = Dg, f = as.integer(f)))
}

# skew weight per bin. Derivation: cross-copy pairs (c-1)(nhat/c)(n - nhat/2) over the balanced C(c,2)(n/c)^2 gives
# g = rho (2 - rho) = 1 - (r - rhat)^2 / r^2, rho = rhat / r. The dispersion clean cells show anyway (NB variance
# rhat + rhat^2/phi0) is subtracted from (r - rhat)^2 WITHOUT truncation, so that over a segment ordinary count
# dispersion averages to g = 1 (a per-bin truncation would leave a one-sided residual of a few percent even in anchor
# cells). The floor c(c-2)/(c-1)^2 (one copy fully lost) is applied to the segment sum in .skew_segment().
.skew_g <- function(r, rhat, phi0) {
  e2 <- (r - rhat)^2 - (rhat + rhat^2 / phi0)
  1 - e2 / r^2
}
# segment sums of A_b g_b for one state c, floored at c(c-2)/(c-1)^2 * A_s
.skew_segment <- function(Ab, g, f, c, A_seg) {
  Gs <- as.numeric(rowsum(Ab * g, f, reorder = TRUE))
  lo <- if (c >= 2) c * (c - 2) / (c - 1)^2 else 0
  pmax(Gs, lo * A_seg)
}

.call_fit_cell <- function(sp, j, binsize, mask, alpha, B, beta1, c_max, amp_ratio, n_profile, copies_range, min_reads,
                           exposure = "standard", phi0 = 40, skew_level = "cell", scale = "overlap", scale_window = 1.35,
                           ladder_penalty = "states", tau = 0, scale_tol = 0.01, zero_state = "ambient") {
  d <- .call_segdata(sp, j, binsize, mask, amp_ratio); seg <- d$seg
  r <- seg$reads; h <- seg$overlaps; D <- d$D; A <- seg$pair_exposure
  if (sum(r) < min_reads) return(NULL)
  S <- length(r); size <- d$phi * seg$n_bins
  cs <- 0:c_max; frac <- ifelse(cs > 0, 1 - (1 - alpha) / pmax(cs, 1), 0)
  skew <- identical(exposure, "skew")
  self <- ifelse(cs > 0, (1 - alpha) * (1 - 1 / pmax(cs, 1)), 0)             # self-term coefficient per state
  amb  <- ifelse(cs > 0, alpha, 0)
  rate <- sum(r) / sum(D)
  # State 0 holds only stray fragments (ambient, mis-mapped): reads anywhere from none up to the ambient share of the
  # mean depth, and overlaps anywhere from none up to all pairs independent (B * A). Both means are set to the observed
  # count within those limits, so the state is decided by how few reads there are, not by their overlap ratio.
  amb0 <- identical(zero_state, "ambient")
  mu0 <- if (amb0) pmin(r, rate * D * (1 - sqrt(1 - alpha)) / sqrt(1 - alpha)) else rep(0, S)
  h0 <- function(Ax) if (amb0) pmin(pmax(h, beta1 * r), beta1 * r + B * Ax) else beta1 * r
  pois0 <- function(M, Ax) { M[, cs == 0] <- .pois_ll(h, h0(Ax)); M }
  grid <- rate / exp(seq(log(copies_range[2]), log(copies_range[1]), length.out = n_profile))
  mean_copies <- rate / grid
  nbf <- if (tau > 0) function(mu) .nb_re_ll(r, mu, size, tau) else function(mu) .nb_ll(r, mu, size)
  LR <- function(lam) { M <- vapply(seq_along(cs), function(k) nbf(if (cs[k] == 0) mu0 else lam * cs[k] * D), numeric(S)); if (is.null(dim(M))) M <- matrix(M, nrow = 1); M }
  # Ladder complexity penalty. A finer ladder (smaller lambda) offers every segment more integer states within the
  # data range, so it fits off-integer segment means better for free; with a uniform prior on each segment's state
  # over the states reachable at that lambda, the log prior is -S log(mean copies) up to a constant. This is the
  # usual penalty for a discrete ladder and it is what stops the reads term from preferring (lambda/2, 2c) and its
  # non-degenerate neighbours whenever segment means are noisy. Applied to the profile, not to the per-segment choice.
  pen <- if (identical(ladder_penalty, "states")) -S * log(mean_copies) else rep(0, n_profile)
  # Scale guard. The reads term alone cannot tell c from 2c (lambda from lambda/2) and, when segment means are
  # noisy or non-integer, it tends to prefer the finer ladder; the overlap term is what fixes the scale, but its
  # weight grows with overlaps per cell and at low depth it loses. The cell-level overlap ratio
  # k = (sum h - beta1 sum r) / sum Aself gives the scale directly, c_bar = (1 - alpha) / (1 - k / B), independent of
  # lambda. With scale = "overlap", the profile is restricted to mean copies within a factor scale_window of c_bar,
  # which excludes the 1.5x and 2x alternatives while leaving the within-window choice to the full likelihood.
  # c_bar is an exposure-weighted mean, sum A / sum (A / c) (A grows with reads squared, so high-copy segments weigh
  # more). With scale = "match", lambda is further restricted to the values whose calls reproduce c_bar under the same
  # weighting to within scale_tol (log scale) of the best achievable match; the full likelihood chooses among those.
  c_overlap <- NA_real_
  wmean <- function(cc, Aself) { p <- cc > 0; sum(Aself[p]) / sum(Aself[p] / cc[p]) }
  guard <- function(ll, Aself, cA = NULL) {
    k <- (sum(h) - beta1 * sum(r)) / sum(Aself)
    cb <- (1 - alpha) / (1 - k / B)
    if (!is.finite(cb) || cb <= 0) return(ll)
    c_overlap <<- cb
    if (identical(scale, "free")) return(ll)
    keep <- mean_copies >= cb / scale_window & mean_copies <= cb * scale_window
    if (!any(keep & is.finite(ll))) return(ll)
    ll[!keep] <- -Inf
    if (identical(scale, "match") && !is.null(cA)) {
      dv <- abs(log(cA / cb)); dv[!is.finite(dv) | !is.finite(ll)] <- Inf
      if (any(is.finite(dv))) ll[dv > min(dv) + scale_tol] <- -Inf
    }
    ll
  }
  # profile fit with a fixed per-segment self exposure Aself (= A for the standard model, = E * A for cell-level skew)
  fit_fixed <- function(Aself, use_guard = TRUE) {
    LH <- vapply(seq_along(cs), function(k) .pois_ll(h, beta1 * r + B * (amb[k] * A + self[k] * Aself)), numeric(S)); if (is.null(dim(LH))) LH <- matrix(LH, nrow = 1)
    LH <- pois0(LH, A)
    cstep <- function(lam) { M <- LR(lam) + LH; best <- max.col(M, ties.method = "first"); list(c = cs[best], ll = sum(M[cbind(seq_len(S), best)])) }
    st <- lapply(grid, cstep); ll <- vapply(st, function(x) x$ll, numeric(1)) + pen; ll[!is.finite(ll)] <- -Inf
    cA <- vapply(st, function(x) wmean(x$c, Aself), numeric(1))
    list(ll = if (use_guard) guard(ll, Aself, cA) else ll, cstep = cstep, LHf = function(lam) LH)
  }
  if (!skew) {
    f0 <- fit_fixed(A); ll <- f0$ll; cstep <- f0$cstep; LHf <- f0$LHf
  } else if (identical(skew_level, "cell")) {
    # two passes: standard fit gives lambda and c_s; the cell's exposure factor E = sum_b A_b g_b / sum_b A_b is then
    # applied uniformly to the self term and the cell is refitted. Per-segment g sums are too noisy in the cells that
    # need the correction (they push single segments of diploid cells to 3); the skew is a cell-level property here.
    bn <- d$bin; pos <- bn$r > 0
    f0 <- fit_fixed(A, use_guard = FALSE)                                    # first pass only supplies lambda c for g (ladder-doubling invariant)
    if (all(!is.finite(f0$ll))) { ll <- f0$ll; cstep <- f0$cstep; LHf <- f0$LHf } else {
      lam0 <- grid[which.max(f0$ll)]; c0 <- f0$cstep(lam0)$c; cb <- c0[bn$f]; use <- pos & cb >= 2
      g <- rep(1, length(bn$r)); g[use] <- .skew_g(bn$r[use], lam0 * cb[use] * binsize * bn$Dg[use], phi0)
      E <- sum(bn$A[use] * g[use]) / sum(bn$A[use]); if (!is.finite(E)) E <- 1
      E <- min(max(E, 0.25), 1.25)
      f1 <- fit_fixed(A * E); ll <- f1$ll; cstep <- f1$cstep; LHf <- f1$LHf
    }
  } else {
    bn <- d$bin; rb <- bn$r; Ab <- bn$A; Db <- bn$Dg; fb <- bn$f
    pos <- rb > 0
    LHf <- function(lam) {
      # per state c >= 2: segment sums of A_b g_b with rhat_b = lam c L D_b (bins with r_b = 0 carry A_b = 0)
      Gs <- matrix(0, S, length(cs))
      for (k in seq_along(cs)) if (cs[k] >= 2) {
        g <- rep(1, length(rb)); g[pos] <- .skew_g(rb[pos], lam * cs[k] * binsize * Db[pos], phi0)
        Gs[, k] <- .skew_segment(Ab, g, fb, cs[k], A)
      }
      M <- vapply(seq_along(cs), function(k) .pois_ll(h, beta1 * r + B * (amb[k] * A + self[k] * Gs[, k])), numeric(S))
      if (is.null(dim(M))) M <- matrix(M, nrow = 1); pois0(M, A)
    }
    cstep <- function(lam) { M <- LR(lam) + LHf(lam); best <- max.col(M, ties.method = "first"); list(c = cs[best], ll = sum(M[cbind(seq_len(S), best)])) }
    st <- lapply(grid, cstep); ll <- vapply(st, function(x) x$ll, numeric(1)) + pen; ll[!is.finite(ll)] <- -Inf
    ll <- guard(ll, A, vapply(st, function(x) wmean(x$c, A), numeric(1)))                                                        # segment level: unweighted A for the cell ratio
  }
  cell_na <- data.frame(lambda = NA_real_, phi = d$phi, log_lik = NA_real_, ll_reads = NA_real_, ll_overlaps = NA_real_,
                        dna_content = NA_real_, dna_content_with_amp = NA_real_, n_segments = S, n_amp_bins = length(d$amp_idx),
                        n_bad_bins = d$n_bad, n_reads = sum(r), n_overlaps = sum(h), overlap_ratio = sum(h) / sum(A), k_X = d$k_X,
                        c_overlap = c_overlap, fallback_segments = d$fallback, stringsAsFactors = FALSE)
  if (all(!is.finite(ll))) return(list(cell = cell_na, seg = NULL, bins = NULL, profile = NULL))
  lam <- grid[which.max(ll)]; best <- cstep(lam)
  Mr <- LR(lam); LH <- LHf(lam); idx <- cbind(seq_len(S), match(best$c, cs))
  seg$copy_number <- as.integer(best$c); seg$ll_reads <- Mr[idx]; seg$ll_overlaps <- LH[idx]
  seg$overlap_ratio <- seg$overlaps / seg$pair_exposure
  seg$expected_overlaps <- beta1 * seg$reads + B * seg$pair_exposure * ifelse(seg$copy_number > 0, 1 - (1 - alpha) / pmax(seg$copy_number, 1), 0)
  exposure_factor <- 1
  if (skew) {
    if (identical(skew_level, "cell") && exists("E", inherits = FALSE)) {
      Gs <- seg$pair_exposure * E; exposure_factor <- E
    } else {
      bn <- d$bin; cb <- seg$copy_number[bn$f]; pos <- bn$r > 0 & cb >= 2
      g <- rep(1, length(bn$r)); g[pos] <- .skew_g(bn$r[pos], lam * cb[pos] * binsize * bn$Dg[pos], phi0)
      Gs <- as.numeric(rowsum(bn$A * g, bn$f, reorder = TRUE))
      lo <- ifelse(seg$copy_number >= 2, seg$copy_number * (seg$copy_number - 2) / pmax(seg$copy_number - 1, 1)^2, 0)
      Gs <- pmax(Gs, lo * seg$pair_exposure)
      exposure_factor <- sum(Gs) / sum(seg$pair_exposure)
    }
    seg$expected_overlaps <- beta1 * seg$reads + B * ifelse(seg$copy_number > 0, alpha * seg$pair_exposure + (1 - alpha) * (1 - 1 / pmax(seg$copy_number, 1)) * Gs, 0)
  }
  out_seg <- seg
  if (!is.null(d$amp)) { amp <- d$amp; amp$copy_number <- as.integer(round(amp$reads / (lam * binsize)))
    amp$ll_reads <- NA; amp$ll_overlaps <- NA; amp$overlap_ratio <- amp$overlaps / amp$pair_exposure; amp$expected_overlaps <- NA
    out_seg <- rbind(seg, amp) }
  cn <- rep(NA_integer_, nrow(sp$bin_coords))
  cn[d$ok] <- seg$copy_number[match(d$sid[d$ok], seg$segment_id)]
  if (length(d$amp_idx)) cn[d$amp_idx] <- as.integer(round(sp$reads[d$amp_idx, j] / (lam * binsize)))
  is_auto <- out_seg$chrom != "chrX"; w <- out_seg$n_bins
  pl <- function(keep) if (any(keep)) sum(out_seg$copy_number[keep] * w[keep]) / sum(w[keep]) else NA_real_
  cell <- cell_na
  cell$lambda <- lam; cell$log_lik <- best$ll; cell$ll_reads <- sum(Mr[idx]); cell$ll_overlaps <- sum(LH[idx])
  cell$dna_content <- pl(is_auto & !out_seg$amplified); cell$dna_content_with_amp <- pl(is_auto)
  cell$exposure_factor <- exposure_factor
  list(cell = cell, seg = out_seg, bins = cn, profile = data.frame(lambda = grid, mean_copies = rate / grid, ll = ll))
}

#' SPLAT copy number and DNA content for the cells of a splat object
#'
#' @param sp splat object holding ONE library, after [splat_calibrate()] (and normally
#'   [splat_segment()]).
#' @param cells cell ids or indices (default: all).
#' @param alpha "library" (the calibrated library alpha for every cell) or "cell" (cell_meta$alpha_cell
#'   for cells that have one, i.e. one-X cells; library alpha otherwise, flagged in alpha_source).
#' @param c_max largest copy number in the fit (amplified bins are uncapped).
#' @param amp_ratio bins deeper than amp_ratio x the cell's median autosomal depth are set aside
#'   and called as round(r / (lambda L)).
#' @param n_profile,copies_range lambda grid: n_profile log-spaced points over mean copies copies_range.
#' @param min_reads cells with fewer masked reads are not fitted.
#' @param exposure "standard": pair exposure A_s for the whole ladder (v0.4 model). "skew": the self part of
#'   the ladder is weighted per bin by g(rho_b) = rho_b (2 - rho_b), rho_b = expected/observed reads, which is the
#'   cross-copy pair count when reads in excess of (or short of) the expectation sit on one copy. Identical to
#'   "standard" when coverage follows the expectation; lowers the expected overlaps in bins with excess coverage.
#'   cell_meta$exposure_factor records sum(A_b g_b)/sum(A_b) per cell (1 = no adjustment).
#' @param skew_level "cell" (default): the skew exposure factor is estimated once per cell from a standard first
#'   pass (E = sum_b A_b g_b / sum_b A_b with g from that pass's lambda and copy numbers) and applied uniformly to the
#'   self term of every segment, then the cell is refitted. "segment": per-segment sums of A_b g_b evaluated inside
#'   the profile likelihood for every lambda and state (slower, and noisier in the cells that need the correction).
#' @param skew_phi0 NB dispersion of a clean cell at this bin size, used by exposure = "skew" to separate ordinary
#'   count dispersion from skew. NULL: median per-cell phi of the calibration anchor cells (cell_meta$is_anchor),
#'   or the upper quartile of all cells' phi when there are no anchors.
#' @param scale "overlap" (default): the lambda profile of each cell is restricted to mean copies within a factor
#'   scale_window of c_overlap = (1 - alpha) / (1 - k / B), the copy number implied by the cell's overall overlap
#'   ratio k = (sum h - beta1 sum r) / sum A (self exposure skew-weighted under exposure = "skew"). This fixes the
#'   scale of the integer ladder with the overlap evidence alone: the reads term cannot separate (lambda, c) from
#'   (lambda/2, 2c) and in noisy or low-depth cells prefers the finer ladder. "free": no restriction (v0.4.0 fit).
#'   cell_meta$c_overlap records the implied value for every fitted cell under either setting.
#' @param scale_tol with scale = "match": lambda is restricted to values whose calls reproduce the cell's overlap scale
#'   (exposure-weighted mean copies, sum A / sum (A / c)) to within scale_tol on the log scale of the closest achievable
#'   match; the full likelihood chooses among those. "match" also applies the scale_window restriction.
#' @param zero_state "ambient" (default): a segment at 0 copies may hold stray reads (up to the ambient share of the
#'   mean depth) and any overlaps among them; "strict": a segment at 0 copies must have no reads (the earlier behaviour,
#'   under which a homozygous deletion with any reads is called 1 and distorts the cell's scale).
#' @param scale_window half-width of the window on the log scale, as a factor (1.35: mean copies in
#'   [c_overlap / 1.35, c_overlap * 1.35], which excludes the 1.5x and 2x alternatives).
#' @param ladder_penalty "states" (default): the profile over lambda carries the log prior -S log(mean copies),
#'   S = number of segments, i.e. a uniform prior on each segment's integer state over the states reachable at that
#'   lambda. A finer ladder fits off-integer segment means better for free; this is the matching complexity cost
#'   (4 to 7 with 32 segments: 18 nats). "none": the v0.4.0 profile. cell_meta$log_lik is the data log-likelihood
#'   in either case.
#' @param reads_model "nb" (default): segment reads are NB around lambda c D. "re": each segment's mean carries a
#'   log-normal random effect with SD tau, integrated out. Coverage of real cells deviates from the integer level by
#'   a few percent over megabases; with "nb" a clean cell's small dispersion turns such a deviation into strong
#'   evidence for a finer ladder (4N cells called 5 or 6 while c_overlap says 4). cell_meta$ll_reads is the marginal
#'   reads log-likelihood under "re".
#' @param tau SD of the segment effect for reads_model = "re". NULL: sp$params$calibration$tau if present, otherwise
#'   [splat_tau()] on the calibration anchor cells. Objects calibrated externally have no anchors and need a value.
#' @param keep_profile store each cell's profile log-likelihood in sp$profiles (for diagnostics).
#' @param workers parallel workers (forking).
#' @return the splat object with calls written in (see file header).
#' @export
runSplat <- function(sp, cells = NULL, alpha = c("library", "cell"), c_max = 10L, amp_ratio = 3,
                       n_profile = 800L, copies_range = c(0.8, 11), min_reads = 20000,
                       exposure = c("standard", "skew"), skew_level = c("cell", "segment"), skew_phi0 = NULL,
                       scale = c("overlap", "match", "free"), scale_window = 1.35, scale_tol = 0.01, zero_state = c("ambient", "strict"),
                       ladder_penalty = c("states", "none"),
                       reads_model = c("nb", "re"), tau = NULL, keep_profile = FALSE, workers = 1L) {
  alpha <- match.arg(alpha); exposure <- match.arg(exposure); skew_level <- match.arg(skew_level); scale <- match.arg(scale); zero_state <- match.arg(zero_state); ladder_penalty <- match.arg(ladder_penalty); reads_model <- match.arg(reads_model)
  if (!is.numeric(scale_window) || length(scale_window) != 1 || !is.finite(scale_window) || scale_window <= 1) stop("scale_window must be a single number > 1.")
  if (exposure == "skew" && is.null(sp$reads_corrected)) message("exposure = \"skew\" without reads_corrected: per-bin GC factor set to 1 (run splat_BiasCorrection() first for the GC-aware expectation).")
  binsize <- as.numeric(sp$params$binsize)
  cal <- sp$params$calibration
  if (is.null(cal)) stop("No calibration: run splat_calibrate(sp, anchor = ...) first.")
  if (nrow(cal) != 1) stop("sp$params$calibration has ", nrow(cal), " rows; one splat object must hold one library (see splat_subset()).")
  if (is.null(cal$beta1) || !is.finite(cal$beta1)) cal$beta1 <- 0
  mask <- .get_mask(sp); sp$bin_coords <- attr(mask, "bin_coords"); attr(mask, "bin_coords") <- NULL
  if (is.null(sp$pair_exposure)) sp$pair_exposure <- pair_exposure(sp, mask)
  if (is.null(sp$segment_id)) message("No segment_id: every cell is called on whole chromosomes (run splat_segment() for sub-chromosomal calls).")
  cell_ids <- colnames(sp$reads)
  idx <- .resolve_cells(sp, cells)
  cm0 <- sp$cell_meta
  b1_cell <- if (!is.null(cm0$beta1_cell)) cm0$beta1_cell[match(cell_ids, cm0$cell_id)] else rep(NA_real_, length(cell_ids))
  a_cell  <- if (alpha == "cell" && !is.null(cm0$alpha_cell)) cm0$alpha_cell[match(cell_ids, cm0$cell_id)] else rep(NA_real_, length(cell_ids))
  if (alpha == "cell" && is.null(cm0$alpha_cell)) warning("alpha = \"cell\" requested but cell_meta has no alpha_cell; using the library alpha for every cell.")
  a_cell[is.finite(a_cell) & (a_cell <= 0 | a_cell >= 1)] <- NA_real_
  tau_used <- 0
  if (reads_model == "re") {
    if (!is.null(tau)) tau_used <- tau else if (!is.null(cal$tau) && is.finite(cal$tau)) tau_used <- cal$tau else {
      if (sum(cm0$is_anchor %in% TRUE) < 10) stop("reads_model = \"re\" needs tau: fewer than 10 anchor cells in this object; pass tau (e.g. splat_tau() of a library from the same protocol).")
      tau_used <- splat_tau(sp, amp_ratio = amp_ratio)$tau
    }
    if (!is.numeric(tau_used) || length(tau_used) != 1 || !is.finite(tau_used) || tau_used < 0) stop("tau must be a single non-negative number.")
    message(sprintf("reads_model = \"re\": tau = %.3f", tau_used))
  }
  phi0 <- 40
  if (exposure == "skew") {
    if (!is.null(skew_phi0)) phi0 <- skew_phi0 else {
      anc <- if (!is.null(cm0$is_anchor)) which(cell_ids %in% cm0$cell_id[cm0$is_anchor %in% TRUE]) else integer(0)
      pool <- if (length(anc) >= 10) anc else idx
      ph <- vapply(pool, function(j) tryCatch(.call_segdata(sp, j, binsize, mask, amp_ratio)$phi, error = function(e) NA_real_), numeric(1))
      phi0 <- if (length(anc) >= 10) stats::median(ph, na.rm = TRUE) else stats::quantile(ph, 0.75, na.rm = TRUE, names = FALSE)
      if (!is.finite(phi0)) phi0 <- 40
    }
    message(sprintf("exposure = \"skew\" (%s level): clean-cell dispersion phi0 = %.1f", skew_level, phi0))
  }
  one <- function(j) {
    b1 <- if (is.finite(b1_cell[j])) b1_cell[j] else cal$beta1
    a  <- if (is.finite(a_cell[j])) a_cell[j] else cal$alpha
    out <- tryCatch(.call_fit_cell(sp, j, binsize, mask, a, cal$B, b1, c_max, amp_ratio, n_profile, copies_range, min_reads, exposure, phi0, skew_level, scale, scale_window, ladder_penalty, tau_used, scale_tol, zero_state),
                    error = function(e) NULL)
    if (is.null(out)) return(NULL)
    out$cell <- cbind(cell_id = cell_ids[j], out$cell, alpha_used = a, alpha_source = if (is.finite(a_cell[j])) "cell" else "library",
                      B_used = cal$B, beta1_used = b1, stringsAsFactors = FALSE)
    if (!is.null(out$seg)) out$seg <- cbind(cell_id = cell_ids[j], out$seg, stringsAsFactors = FALSE)
    if (!keep_profile) out$profile <- NULL
    out$j <- j; out
  }
  res <- if (workers > 1L && .Platform$OS.type != "windows") parallel::mclapply(idx, one, mc.cores = workers) else lapply(idx, one)
  res <- Filter(Negate(is.null), res)
  if (!length(res)) stop("No cells could be fitted.")
  cells_df <- do.call(rbind, lapply(res, `[[`, "cell")); rownames(cells_df) <- NULL

  # ---- write back ----
  if (is.null(sp$copy_number)) sp$copy_number <- matrix(NA_integer_, nrow(sp$bin_coords), ncol(sp$reads), dimnames = dimnames(sp$reads))
  if (is.null(sp$cn_calls)) { sp$cn_calls <- vector("list", ncol(sp$reads)); names(sp$cn_calls) <- cell_ids }
  if (keep_profile && is.null(sp$profiles)) { sp$profiles <- vector("list", ncol(sp$reads)); names(sp$profiles) <- cell_ids }
  for (o in res) { if (!is.null(o$bins)) sp$copy_number[, o$j] <- o$bins; sp$cn_calls[[o$j]] <- o$seg; if (keep_profile) sp$profiles[[o$j]] <- o$profile }
  cm <- sp$cell_meta; if (is.null(cm)) cm <- data.frame(cell_id = cell_ids, stringsAsFactors = FALSE)
  cm <- cm[match(cell_ids, cm$cell_id), , drop = FALSE]
  for (v in setdiff(names(cells_df), "cell_id")) { if (is.null(cm[[v]])) cm[[v]] <- NA; cm[[v]][match(cells_df$cell_id, cell_ids)] <- cells_df[[v]] }
  sp$cell_meta <- cm
  sp$params$call <- list(alpha = alpha, exposure = exposure, skew_level = if (exposure == "skew") skew_level else NA,
                         skew_phi0 = if (exposure == "skew") phi0 else NA, scale = scale, scale_window = if (scale != "free") scale_window else NA, scale_tol = if (scale == "match") scale_tol else NA, zero_state = zero_state, ladder_penalty = ladder_penalty, reads_model = reads_model, tau = if (reads_model == "re") tau_used else NA, c_max = c_max, amp_ratio = amp_ratio, n_profile = n_profile, copies_range = copies_range,
                         min_reads = min_reads, n_cells_fitted = nrow(cells_df), n_alpha_cell = sum(cells_df$alpha_source == "cell"),
                         version = "runSplat 0.4.4", timestamp = format(Sys.time()))
  message(sprintf("runSplat: fitted %d of %d cells (alpha = %s%s, exposure = %s)", nrow(cells_df), length(idx), alpha,
                  if (alpha == "cell") sprintf(", %d with a per-cell value", sum(cells_df$alpha_source == "cell")) else "", exposure))
  invisible(sp)
}

#' Per-segment table of all called cells (long format)
#' @param sp splat object after \code{runSplat()}.
#' @export
splat_segments_table <- function(sp) { s <- Filter(Negate(is.null), sp$cn_calls); out <- do.call(rbind, s); rownames(out) <- NULL; out }

#' Segment-scale coverage deviation (tau) from cells of known state
#'
#' For each cell, autosomal segments are taken to share one copy number (true for the calibration anchors: one-X
#' diploid cells). tau^2 is the variance of log(reads / expected) across segments in excess of the NB sampling
#' variance, weighted by segment size; the library value is the median over cells.
#' @param sp splat object after [splat_segment()] (and [splat_calibrate()] when `cells` is NULL).
#' @param cells cell ids; default the calibration anchors (cell_meta$is_anchor).
#' @param min_bins segments with fewer bins are skipped.
#' @param amp_ratio as in [runSplat()].
#' @param method "moment" (default): plain weighted variance of all segments. "robust": segments lying on another copy-number level (more than 2.5 robust SDs from the cell's
#'   median level and closer to k / baseline; robust SD refined over 3 passes) are measured from that level, so real copy-number steps in
#'   the anchor cells do not count as noise. Pass the result to runSplat(tau = ).
#' @param baseline copy number of the anchor cells' modal level (2).
#' @return list(tau, tau2_cell, n)
#' @export
splat_tau <- function(sp, cells = NULL, min_bins = 10, amp_ratio = 3, method = c("moment", "robust"), baseline = 2) {
  method <- match.arg(method)
  binsize <- as.numeric(sp$params$binsize); cm <- sp$cell_meta
  mask <- .get_mask(sp); sp$bin_coords <- attr(mask, "bin_coords"); attr(mask, "bin_coords") <- NULL
  if (is.null(sp$pair_exposure)) sp$pair_exposure <- pair_exposure(sp, mask)
  if (is.null(cells)) cells <- cm$cell_id[cm$is_anchor %in% TRUE]
  if (!length(cells)) stop("No anchor cells: run splat_calibrate() or pass cells.")
  wmed <- function(x, w) { o <- order(x); x[o][which(cumsum(w[o]) / sum(w) >= 0.5)[1]] }
  v <- vapply(match(cells, colnames(sp$reads)), function(j) {
    d <- tryCatch(.call_segdata(sp, j, binsize, mask, amp_ratio), error = function(e) NULL); if (is.null(d)) return(NA_real_)
    s <- d$seg; keep <- s$chrom != "chrX" & s$n_bins >= min_bins & s$reads > 0; if (sum(keep) < 5) return(NA_real_)
    e <- log(s$reads[keep] / d$D[keep]); w <- s$n_bins[keep]; sv <- 1 / s$reads[keep] + 1 / (d$phi * s$n_bins[keep])
    if (method == "robust") {
      # Segments that sit on another copy-number level are real steps, not noise: a segment more than 2.5 robust SDs
      # from the cell's median level and closer to another level (k / baseline) is measured from that level.
      # The robust SD is re-estimated after each pass (3 passes), since steps inflate it at first.
      e <- e - wmed(e, w); e0 <- e
      for (it in 1:3) {
        s0 <- 1.4826 * wmed(abs(e), w)
        k <- pmax(1, round(baseline * exp(e0))); step <- k != baseline & abs(e0) > 2.5 * s0
        e <- e0; e[step] <- e0[step] - log(k[step] / baseline)
      }
    }
    e <- e - sum(w * e) / sum(w)
    sum(w * (e^2 - sv)) / sum(w) * length(e) / (length(e) - 1)
  }, numeric(1))
  list(tau = sqrt(max(stats::median(v, na.rm = TRUE), 0)), tau2_cell = v, n = sum(is.finite(v)), method = method)
}
