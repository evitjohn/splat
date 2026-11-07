################################################################################
# R/splat_qc.R
#
# Per-cell overlap statistics, the chrX one-X / two-X mode threshold, the
# LOH / monosomy anchor screen, pair exposure, and the small Poisson-NNLS
# solver used by the calibration. No modelling decisions live here.
################################################################################

#' Pair exposure A_b = t_b r_b (r_b - 1) / L for every bin and cell (matrix; masked bins NA)
#' @param sp splat object.
#' @param mask optional logical bin mask; masked-out bins get NA.
#' @export
pair_exposure <- function(sp, mask = NULL) {
  L <- as.numeric(sp$params$binsize)
  Tm <- sp$mean_fragment_length; Tm[!is.finite(Tm)] <- 0
  A <- Tm * sp$reads * (sp$reads - 1) / L
  if (!is.null(mask)) A[!mask, ] <- NA
  A
}

#' The SPLAT bin mask of an object (logical vector). Builds it for objects that predate
#' bin_coords$splat_mask (see .splat_mask_bins in bias_correction.R).
#' @noRd
.get_mask <- function(sp, genome = NULL) {
  if (is.null(sp$bin_coords$splat_mask)) {
    genome <- genome %||% sp$params$genome %||% "hg38"
    message("bin_coords has no splat_mask column (object predates it): building hotspot/PAR/chrY mask for ", genome, ".")
    sp$bin_coords <- .splat_mask_bins(sp$bin_coords, genome = genome)
  }
  m <- as.logical(sp$bin_coords$splat_mask); m[is.na(m)] <- FALSE
  attr(m, "bin_coords") <- sp$bin_coords
  m
}

#' Per-cell overlap statistics (one row per cell)
#'
#' k_X = chrX overlap ratio sum(h)/sum(A); k_auto likewise on autosomes; k_auto_modal = median of
#' per-chromosome ratios; mapd = median absolute pairwise difference of log2 depth; noise = MAD of
#' first differences of the GC-corrected ratio; frac_amp = fraction of bins above amp_ratio x median.
#' @param sp splat object.
#' @param mask logical bin mask.
#' @param amp_ratio bins deeper than amp_ratio x the cell's median are excluded as amplified.
#' @export
cell_stats <- function(sp, mask, amp_ratio = 3) {
  bc <- sp$bin_coords; chrom <- .chrom_norm(bc$chrom); L <- as.numeric(sp$params$binsize)
  isx <- chrom == "chrX"; auto <- mask & !isx
  R <- sp$reads; H <- sp$overlaps; Tm <- sp$mean_fragment_length; RC <- sp$reads_corrected
  n <- ncol(R)
  out <- data.frame(cell_id = colnames(R), stringsAsFactors = FALSE)
  for (v in c("n_reads_masked", "n_overlaps_masked", "med_depth", "k_X", "k_auto", "k_auto_modal", "mapd", "noise", "frac_amp"))
    out[[v]] <- NA_real_
  for (j in seq_len(n)) {
    r <- as.numeric(R[, j]); h <- as.numeric(H[, j]); tb <- as.numeric(Tm[, j]); tb[!is.finite(tb)] <- 0
    A <- tb * r * (r - 1) / L
    med <- stats::median(r[auto]); ok <- mask & r <= amp_ratio * med
    x <- ok & isx; a <- ok & !isx
    kchr <- tapply(h[a], chrom[a], sum) / tapply(A[a], chrom[a], sum)
    out$n_reads_masked[j] <- sum(r[mask]); out$n_overlaps_masked[j] <- sum(h[mask]); out$med_depth[j] <- med
    out$k_X[j] <- sum(h[x]) / sum(A[x]); out$k_auto[j] <- sum(h[a]) / sum(A[a])
    out$k_auto_modal[j] <- stats::median(kchr, na.rm = TRUE); out$frac_amp[j] <- mean(r[mask] > amp_ratio * med)
    ra <- r[auto]; ra <- ra / stats::median(ra); out$mapd[j] <- stats::median(abs(diff(log2(ra[ra > 0]))))
    if (!is.null(RC)) { cr <- as.numeric(RC[auto, j]); cr <- cr[is.finite(cr)]; out$noise[j] <- stats::median(abs(diff(cr))) * 1.4826 / sqrt(2) }
  }
  out
}

#' Valley between the one-X and two-X modes of the per-cell chrX overlap ratio
#'
#' Returns `default` (with attribute "found" = FALSE) when fewer than two modes are found.
#' @param kx per-cell chrX overlap ratios.
#' @param default value returned when no valley is found.
#' @param lo,hi range of ratios considered.
#' @export
kx_threshold <- function(kx, default = 0.25, lo = 0.02, hi = 0.7) {
  kx <- kx[is.finite(kx) & kx > lo & kx < hi]
  if (length(kx) < 30) return(structure(default, found = FALSE))
  d <- stats::density(kx, bw = 0.03, from = lo, to = hi, n = 512)
  y <- d$y; pk <- which(diff(sign(diff(y))) == -2) + 1
  if (length(pk) < 2) return(structure(default, found = FALSE))
  pk <- sort(pk[order(y[pk], decreasing = TRUE)][1:2])
  structure(d$x[pk[1] + which.min(y[pk[1]:pk[2]]) - 1], found = TRUE)
}

#' Exact weighted NNLS for a small number of columns (active-set enumeration).
#' @noRd
nnls_small <- function(X, y, w) {
  p <- ncol(X); best <- NULL; best_sse <- Inf; sw <- sqrt(w); Xw <- X * sw; yw <- y * sw
  for (k in 0:(2^p - 1)) {
    S <- which(bitwAnd(k, 2^(0:(p - 1))) > 0)
    if (length(S) == 0) { b <- numeric(p); sse <- sum(yw^2) }
    else { fit <- tryCatch(qr.coef(qr(Xw[, S, drop = FALSE]), yw), error = function(e) NULL)
      if (is.null(fit) || any(!is.finite(fit)) || any(fit < 0)) next
      b <- numeric(p); b[S] <- fit; sse <- sum((yw - Xw %*% b)^2) }
    if (sse < best_sse) { best_sse <- sse; best <- b }
  }
  best
}

#' Poisson-weighted NNLS by IRLS (= constrained Poisson GLM with identity link)
#' @param X design matrix.
#' @param y counts.
#' @param offset fixed offset added to the mean.
#' @param max_iter,tol IRLS iterations and relative tolerance.
#' @param mu_floor floor on the mean used for the weights.
#' @export
pois_nnls <- function(X, y, offset = 0, max_iter = 25, tol = 1e-7, mu_floor = 0.25) {
  w <- rep(1, length(y)); b <- nnls_small(X, y - offset, w)
  for (it in seq_len(max_iter)) {
    mu <- offset + as.numeric(X %*% b); w <- 1 / pmax(mu, mu_floor)
    b_new <- nnls_small(X, y - offset, w)
    if (max(abs(b_new - b) / pmax(abs(b), 1e-8)) < tol) { b <- b_new; break }
    b <- b_new
  }
  mu <- offset + as.numeric(X %*% b)
  dev <- 2 * sum(ifelse(y > 0, y * log(y / pmax(mu, 1e-12)), 0) - (y - mu))
  list(coef = b, deviance = dev, n = length(y))
}

#' Screen for one-copy regions (chromosome arms) usable as anchors when there is no chrX anchor
#'
#' A one-copy arm has relative depth near half the cell's modal depth AND an overlap ratio far
#' below the cell's modal ratio. Returns one row per (cell, arm) candidate; use the recurrent ones
#' after confirming they are real LOH / monosomy and not noise.
#' @param sp splat object.
#' @param mask logical bin mask (default: the object's splat_mask).
#' @param min_bins minimum masked bins per arm.
#' @param depth_max,k_max a candidate arm has relative depth below depth_max and overlap ratio below k_max.
#' @param amp_ratio bins deeper than amp_ratio x the cell's median are excluded.
#' @export
find_one_copy_regions <- function(sp, mask = NULL, min_bins = 15, depth_max = 0.65, k_max = 0.25, amp_ratio = 3) {
  bc <- sp$bin_coords; chrom <- .chrom_norm(bc$chrom)
  if (is.null(mask)) mask <- .get_mask(sp)
  arm <- if (!is.null(bc$arm) && !all(is.na(bc$arm))) paste0(chrom, bc$arm) else chrom
  A_all <- pair_exposure(sp, mask)
  out <- lapply(seq_len(ncol(sp$reads)), function(j) {
    r <- as.numeric(sp$reads[, j]); h <- as.numeric(sp$overlaps[, j]); A <- as.numeric(A_all[, j]); A[!is.finite(A)] <- 0
    auto <- mask & !(chrom %in% c("chrX", "chrY")); med <- stats::median(r[auto]); ok <- mask & r <= amp_ratio * med
    f <- factor(arm[ok], levels = unique(arm[ok]))
    n <- tapply(ok[ok], f, length); dep <- tapply(r[ok], f, sum) / n / med; k <- tapply(h[ok], f, sum) / tapply(A[ok], f, sum)
    kmod <- stats::median(k[n >= min_bins & dep > 0.8 & dep < 1.2], na.rm = TRUE)
    cand <- n >= min_bins & dep < depth_max & is.finite(k) & k < k_max
    if (!any(cand)) return(NULL)
    data.frame(cell_id = colnames(sp$reads)[j], region = names(n)[cand], n_bins = as.numeric(n[cand]), depth_ratio = as.numeric(dep[cand]),
               k = as.numeric(k[cand]), k_modal = kmod, stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, out); if (is.null(res)) return(data.frame())
  rownames(res) <- NULL; res
}

#' Summarise the one-copy screen: regions by number of cells flagged
#' @param cand output of \code{find_one_copy_regions()}.
#' @param n_cells number of cells screened (for the fraction).
#' @export
summarise_one_copy_regions <- function(cand, n_cells) {
  if (!nrow(cand)) return(data.frame())
  t <- as.data.frame(table(region = cand$region), stringsAsFactors = FALSE)
  t$frac_cells <- t$Freq / n_cells; t <- t[order(-t$Freq), ]; rownames(t) <- NULL; t
}
