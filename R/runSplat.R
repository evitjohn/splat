################################################################################
# R/runSplat.R -- SPLAT copy-number and DNA-content calls
#
# Model (per cell, segments s, bins b in s, bin length L):
#   reads            r_s ~ NB(lambda c_s D_s, size = phi n_s)
#   overlaps | reads h_s ~ Poisson(beta1 r_s + B A_s [1 - (1 - alpha)/c_s]),
#                    A_s = sum_b t_b r_b (r_b - 1)/L   (pair exposure)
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
       k_X = sum(h_all[x]) / sum(A_all[x]), n_bad = sum(bad & mask), med_depth = med)
}

.call_fit_cell <- function(sp, j, binsize, mask, alpha, B, beta1, c_max, amp_ratio, n_profile, copies_range, min_reads) {
  d <- .call_segdata(sp, j, binsize, mask, amp_ratio); seg <- d$seg
  r <- seg$reads; h <- seg$overlaps; D <- d$D; A <- seg$pair_exposure
  if (sum(r) < min_reads) return(NULL)
  S <- length(r); size <- d$phi * seg$n_bins
  cs <- 0:c_max; frac <- ifelse(cs > 0, 1 - (1 - alpha) / pmax(cs, 1), 0)
  LH <- vapply(seq_along(cs), function(k) .pois_ll(h, beta1 * r + B * A * frac[k]), numeric(S)); if (is.null(dim(LH))) LH <- matrix(LH, nrow = 1)
  LR <- function(lam) { M <- vapply(seq_along(cs), function(k) .nb_ll(r, lam * cs[k] * D, size), numeric(S)); if (is.null(dim(M))) M <- matrix(M, nrow = 1); M }
  cstep <- function(lam) { M <- LR(lam) + LH; best <- max.col(M, ties.method = "first"); list(c = cs[best], ll = sum(M[cbind(seq_len(S), best)])) }
  rate <- sum(r) / sum(D)
  grid <- rate / exp(seq(log(copies_range[2]), log(copies_range[1]), length.out = n_profile))
  ll <- vapply(grid, function(l) cstep(l)$ll, numeric(1)); ll[!is.finite(ll)] <- -Inf
  cell_na <- data.frame(lambda = NA_real_, phi = d$phi, log_lik = NA_real_, ll_reads = NA_real_, ll_overlaps = NA_real_,
                        dna_content = NA_real_, dna_content_with_amp = NA_real_, n_segments = S, n_amp_bins = length(d$amp_idx),
                        n_bad_bins = d$n_bad, n_reads = sum(r), n_overlaps = sum(h), overlap_ratio = sum(h) / sum(A), k_X = d$k_X,
                        fallback_segments = d$fallback, stringsAsFactors = FALSE)
  if (all(!is.finite(ll))) return(list(cell = cell_na, seg = NULL, bins = NULL, profile = NULL))
  lam <- grid[which.max(ll)]; best <- cstep(lam)
  Mr <- LR(lam); idx <- cbind(seq_len(S), match(best$c, cs))
  seg$copy_number <- as.integer(best$c); seg$ll_reads <- Mr[idx]; seg$ll_overlaps <- LH[idx]
  seg$overlap_ratio <- seg$overlaps / seg$pair_exposure
  seg$expected_overlaps <- beta1 * seg$reads + B * seg$pair_exposure * (1 - (1 - alpha) / pmax(seg$copy_number, 1)) * (seg$copy_number > 0)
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
#' @param keep_profile store each cell's profile log-likelihood in sp$profiles (for diagnostics).
#' @param workers parallel workers (forking).
#' @return the splat object with calls written in (see file header).
#' @export
runSplat <- function(sp, cells = NULL, alpha = c("library", "cell"), c_max = 10L, amp_ratio = 3,
                       n_profile = 800L, copies_range = c(0.8, 11), min_reads = 20000,
                       keep_profile = FALSE, workers = 1L) {
  alpha <- match.arg(alpha)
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
  one <- function(j) {
    b1 <- if (is.finite(b1_cell[j])) b1_cell[j] else cal$beta1
    a  <- if (is.finite(a_cell[j])) a_cell[j] else cal$alpha
    out <- tryCatch(.call_fit_cell(sp, j, binsize, mask, a, cal$B, b1, c_max, amp_ratio, n_profile, copies_range, min_reads),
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
  sp$params$call <- list(alpha = alpha, c_max = c_max, amp_ratio = amp_ratio, n_profile = n_profile, copies_range = copies_range,
                         min_reads = min_reads, n_cells_fitted = nrow(cells_df), n_alpha_cell = sum(cells_df$alpha_source == "cell"),
                         version = "runSplat 0.4", timestamp = format(Sys.time()))
  message(sprintf("runSplat: fitted %d of %d cells (alpha = %s%s)", nrow(cells_df), length(idx), alpha,
                  if (alpha == "cell") sprintf(", %d with a per-cell value", sum(cells_df$alpha_source == "cell")) else ""))
  invisible(sp)
}

#' Per-segment table of all called cells (long format)
#' @param sp splat object after \code{runSplat()}.
#' @export
splat_segments_table <- function(sp) { s <- Filter(Negate(is.null), sp$cn_calls); out <- do.call(rbind, s); rownames(out) <- NULL; out }
