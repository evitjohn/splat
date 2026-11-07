################################################################################
# R/splat_calibrate.R -- library-level calibration of (alpha, B, beta1)
#
# Model per bin b of cell j (bin length L, reads r, overlapping pairs h, mean
# fragment length t, pair exposure A = t r (r - 1) / L):
#
#     E[h | r] = beta1 * r + B * A * [1 - (1 - alpha) / c]
#
# On anchor rows c is known. Two states give the ladder k_c = B [1 - (1-alpha)/c]:
# with k1 = B alpha (c = 1) and k2 = B (1 + alpha)/2 (c = 2), B = 2 k2 - k1, alpha = k1 / B.
# General states: v = (k_b - k_a)/(1/c_a - 1/c_b), B = k_a + v/c_a, alpha = 1 - v/B.
# Fit: Poisson-weighted NNLS by IRLS (= Poisson GLM, identity link, non-negative), exact.
#
# One splat object = one library (one preparation sequenced on one run): alpha, B and
# beta1 are properties of that unit, so the calibration is one row. Split multi-library
# objects first (splat_subset()).
#
# anchor = "chrX"      (default) label-free: the per-cell chrX overlap ratio k_X is bimodal in
#                      a male sample; anchors = one-X mode, QC-passing. c = 1 on chrX, c = 2 on
#                      the cell's "two-copy" autosomes (per-chromosome k within k_tol of the
#                      cell's median). Primary route.
# anchor = "known"     user-declared states: `anchors` = data.frame(cell_id, region, copy_number).
#                      region: "chr13", "chr9p", "autosomes", "chrX", or "autosomes_modal"
#                      (the two-copy-chromosome rule). One state needs B_fixed.
# anchor = "regions"   female / no one-X mode: `regions` = confirmed one-copy arms (run
#                      find_one_copy_regions() first and confirm the recurrent ones). Cells in
#                      which the screen flags a region give c = 1 on it and c = 2 on their
#                      modal autosomes.
# anchor = "external"  `calib` = list/data.frame with alpha, B[, beta1] from another library of
#                      the same protocol AND run. Weak for alpha (alpha is library x run).
#
# beta1 (near-duplicate pairs per fragment), in order of preference:
#   1. sp$cell_meta$beta1_cell from process_bam()'s fragment-level near-duplicate count
#      (read-weighted library mean here; per cell in runSplat()).
#   2. `beta1 = <number>` from the user (flagged fixed_user_value).
#   3. 0 with a message. beta1 is NOT identifiable from bin counts (it sits on a ridge with
#      k1); "free" fits it anyway and flags it fitted_from_bins.
#
# Writes: sp$pair_exposure, per-cell columns in cell_meta (n_reads_masked, n_overlaps_masked,
# med_depth, k_X, k_auto, k_auto_modal, mapd, noise, frac_amp, calib_half, qc_pass, kx_threshold,
# kx_mode, is_anchor, n_chr_two_copy, alpha_cell, B_cell), sp$params$calibration (one row) and
# sp$params$calibration_settings.
################################################################################

#' Calibrate SPLAT library parameters and store them in the splat object
#'
#' @param sp splat object (after \code{splat_BiasCorrection()}; segmentation is not required).
#' @param anchor "chrX" (default), "known", "regions" or "external"; see the file header.
#' @param anchors for "known": data.frame with columns cell_id, region, copy_number.
#' @param regions for "regions": character vector of confirmed one-copy arms / chromosomes.
#' @param calib for "external": list or one-row data.frame with alpha, B (and beta1).
#' @param library_id label stored with the calibration (default: sp$params$library_id or "library").
#' @param beta1 NULL (use cell_meta$beta1_cell if present, else 0), a number, or "free" (chrX anchor only).
#' @param B_fixed for a single declared state: the pair-production scale to assume.
#' @param genome "hg38" or "hg19" (default: sp$params$genome).
#' @param amp_ratio bins deeper than amp_ratio x the cell's median are excluded as amplified.
#' @param min_reads,max_mapd QC for anchor cells (masked reads, MAPD).
#' @param k_tol a chromosome counts as two-copy when its overlap ratio is within k_tol of the cell's median.
#' @param half_split use a seeded random half of the cells for calibration and hold the other half out.
#' @param seed,n_boot random seed and number of bootstrap replicates for standard errors (0 = none).
#' @param verbose print the calibration summary.
#' @return the splat object with the calibration row, per-cell statistics and pair exposure attached.
#' @export
splat_calibrate <- function(sp, anchor = c("chrX", "known", "regions", "external"),
                            anchors = NULL, regions = NULL, calib = NULL,
                            library_id = NULL, beta1 = NULL, B_fixed = NULL, genome = NULL,
                            amp_ratio = 3, min_reads = 3e5, max_mapd = 0.25, k_tol = 0.08,
                            half_split = TRUE, seed = 20261019, n_boot = 200, verbose = TRUE) {
  anchor <- match.arg(anchor)
  for (nm in c("reads", "overlaps", "mean_fragment_length", "bin_coords")) if (is.null(sp[[nm]])) stop("splat object has no '", nm, "'.")
  sp$params$binsize <- as.numeric(sp$params$binsize)
  genome <- genome %||% sp$params$genome %||% "hg38"
  if (is.null(library_id)) library_id <- sp$params$library_id %||% "library"
  sp$params$library_id <- library_id
  cn <- colnames(sp$reads); n <- length(cn)

  # ---- mask, pair exposure, per-cell statistics (all anchor types) ----
  mask <- .get_mask(sp, genome); sp$bin_coords <- attr(mask, "bin_coords"); attr(mask, "bin_coords") <- NULL
  sp$pair_exposure <- pair_exposure(sp, mask)
  cs <- cell_stats(sp, mask, amp_ratio)
  set.seed(seed); cs$calib_half <- "A"
  if (half_split) { cs$calib_half <- "B"; cs$calib_half[sample(n, floor(n / 2))] <- "A" }
  cs$qc_pass <- cs$n_reads_masked >= min_reads & cs$mapd <= max_mapd & is.finite(cs$k_X)
  thr <- kx_threshold(cs$k_X[cs$n_reads_masked >= 2e5]); thr_found <- isTRUE(attr(thr, "found")); thr <- as.numeric(thr)
  cs$kx_threshold <- thr
  cs$kx_mode <- ifelse(cs$k_X < thr, "oneX", ifelse(cs$k_X > 0.38, "twoX", "intermediate"))
  cs$is_anchor <- FALSE; cs$n_chr_two_copy <- NA_integer_; cs$alpha_cell <- NA_real_; cs$B_cell <- NA_real_
  b1_cell <- if (!is.null(sp$cell_meta$beta1_cell)) sp$cell_meta$beta1_cell[match(cs$cell_id, sp$cell_meta$cell_id)] else NULL

  # ---- beta1 ----
  if (!is.null(b1_cell) && any(is.finite(b1_cell))) {
    i <- is.finite(b1_cell); b1 <- stats::weighted.mean(b1_cell[i], cs$n_reads_masked[i]); b1_src <- "fragment_level_mean"
  } else if (is.null(beta1)) { b1 <- 0; b1_src <- "default_zero"
    if (verbose && anchor != "external") message("No beta1 supplied and no beta1_cell in cell_meta: using beta1 = 0 (alpha will absorb near-duplicates).")
  } else if (identical(beta1, "free")) { b1 <- "free"; b1_src <- "fitted_from_bins" }
  else { b1 <- as.numeric(beta1); b1_src <- "fixed_user_value" }

  chrom <- .chrom_norm(sp$bin_coords$chrom)
  est <- NULL; d <- NULL; se <- c(beta1 = NA, k1 = NA, k2 = NA, B = NA, alpha = NA); extra <- list()

  if (anchor == "chrX") {
    cells <- which(cs$calib_half == "A" & cs$qc_pass & cs$kx_mode == "oneX")
    if (length(cells) < 10 || !thr_found) {
      scr <- find_one_copy_regions(sp, mask); top <- summarise_one_copy_regions(scr, n)
      hint <- if (nrow(top)) paste0("\nOne-copy screen (find_one_copy_regions) top candidates: ",
                paste(sprintf("%s (%d cells)", head(top$region, 6), head(top$Freq, 6)), collapse = ", "),
                ".\nIf these are real LOH / monosomy, calibrate with anchor = \"regions\", regions = c(...).") else ""
      stop(sprintf("anchor = \"chrX\": only %d anchor cells (one-X mode%s, QC, half %s). The sample may be female or all-WGD; or lower min_reads/max_mapd or set half_split = FALSE.%s",
                   length(cells), if (thr_found) "" else " not found", if (half_split) "A" else "A = all", hint))
    }
    cs$is_anchor[cells] <- TRUE
    d <- calib_rows(sp, mask, cells, amp_ratio, k_tol)
    f <- fit_rows(d, b1)
    if (n_boot > 0) se <- bootstrap_cells(d, b1, n_boot)
    est <- c(k1 = unname(f["k1"]), k2 = unname(f["k2"]), B = unname(f["B"]), alpha = unname(f["alpha"]), beta1 = unname(f["beta1"]))
    cs$n_chr_two_copy[cells] <- as.integer(tapply(d$n_chr_kept, d$cell, `[`, 1)[as.character(cells)])
    extra <- list(n_rows = unname(f["n_rows"]), naive_alpha = unname(f["naive_alpha"]), naive_B = unname(f["naive_B"]),
                  deviance = unname(f["deviance"]), method = "ladder_chrX_oneX", states = "1,2")
  } else if (anchor %in% c("known", "regions")) {
    if (anchor == "regions") {
      if (is.null(regions)) {
        scr <- find_one_copy_regions(sp, mask); top <- summarise_one_copy_regions(scr, n)
        stop("anchor = \"regions\" needs `regions` = the confirmed one-copy regions. Screen result (region: cells flagged): ",
             if (nrow(top)) paste(sprintf("%s: %d", head(top$region, 10), head(top$Freq, 10)), collapse = ", ") else "none found")
      }
      scr <- find_one_copy_regions(sp, mask); scr <- scr[scr$region %in% regions, ]
      if (!nrow(scr)) stop("No cell has a one-copy call on ", paste(regions, collapse = ", "), ".")
      ok_cells <- cs$cell_id[cs$qc_pass & (cs$calib_half == "A")]
      scr <- scr[scr$cell_id %in% ok_cells, ]
      anchors <- rbind(data.frame(cell_id = scr$cell_id, region = scr$region, copy_number = 1, stringsAsFactors = FALSE),
                       data.frame(cell_id = unique(scr$cell_id), region = "autosomes_modal", copy_number = 2, stringsAsFactors = FALSE))
      extra$regions <- paste(regions, collapse = ",")
    }
    if (is.null(anchors) || !all(c("cell_id", "region", "copy_number") %in% names(anchors))) stop("`anchors` must have columns cell_id, region, copy_number.")
    if (identical(b1, "free")) stop("beta1 = \"free\" is only available with anchor = \"chrX\".")
    d <- known_rows(sp, mask, anchors, amp_ratio, k_tol, exclude = if (anchor == "regions") regions else NULL)
    if (is.null(d) || !nrow(d)) stop("No anchor rows.")
    cs$is_anchor[match(unique(anchors$cell_id), cs$cell_id)] <- TRUE
    kf <- fit_known(d, b1, B_fixed); est <- kf$est; k_states <- kf$k; states <- kf$states
    if (n_boot > 0) { set.seed(seed); cells_u <- unique(d$cell); idx <- split(seq_len(nrow(d)), d$cell)
      reps <- replicate(n_boot, { s <- sample(cells_u, replace = TRUE); ii <- unlist(idx[as.character(s)]); fit_known(d[ii, ], b1, B_fixed)$est })
      sdv <- apply(reps, 1, stats::sd); se[c("B", "alpha")] <- sdv[c("B", "alpha")] }
    extra <- c(extra, list(n_rows = nrow(d), method = if (length(states) >= 2) "ladder_declared_states" else "single_state_B_fixed",
                           states = paste(states, collapse = ","), deviance = kf$deviance))
    sp$params$calibration_states <- data.frame(copy_number = states, k = unname(k_states), n_rows = as.numeric(table(factor(d$c, levels = states))))
  } else {   # external
    if (is.null(calib)) stop("anchor = \"external\" needs `calib` (alpha, B[, beta1]).")
    if (is.data.frame(calib)) { if (nrow(calib) != 1) stop("calib must have one row."); calib <- as.list(calib) }
    for (v in c("alpha", "B")) if (is.null(calib[[v]])) stop("calib needs alpha and B (and optionally beta1).")
    if (!is.null(calib$beta1) && b1_src != "fragment_level_mean") { b1 <- as.numeric(calib$beta1); b1_src <- "external" }
    est <- c(k1 = NA, k2 = NA, B = as.numeric(calib$B), alpha = as.numeric(calib$alpha), beta1 = as.numeric(b1))
    extra <- list(method = "external", external_library = calib$library_id %||% NA_character_)
    if (verbose) message("External calibration: alpha is library x run specific; use only for the same protocol and sequencing run.")
  }

  # ---- per-cell alpha and B from the chrX anchor, for every one-X cell (QC; not fitted) ----
  if (thr_found || anchor == "chrX") for (j in which(cs$kx_mode == "oneX" & is.finite(cs$k_X))) {
    r <- as.numeric(sp$reads[, j]); h <- as.numeric(sp$overlaps[, j]); A <- as.numeric(sp$pair_exposure[, j])
    x <- mask & chrom == "chrX" & r <= amp_ratio * cs$med_depth[j]
    kx_adj <- (sum(h[x]) - est["beta1"] * sum(r[x])) / sum(A[x], na.rm = TRUE)
    cs$alpha_cell[j] <- kx_adj / est["B"]; cs$B_cell[j] <- 2 * cs$k_auto_modal[j] - kx_adj
  }

  # ---- sanity checks ----
  if (is.finite(est["B"]) && (est["B"] < 0.93 || est["B"] > 1.08) && anchor != "external")
    warning(sprintf("B = %.3f is outside 0.93-1.08. On PCR-free data B ~ 1; a larger value usually means the 'two-copy' anchor state is not two copies (modal state != 2 in the anchor cells), a smaller one that the one-copy state is not one copy.", est["B"]))
  if (is.finite(est["alpha"]) && est["alpha"] > 0.4) warning(sprintf("alpha = %.2f: the overlap ladder saturates above ~4 copies at this level.", est["alpha"]))

  calib_row <- data.frame(library_id = library_id, anchor = anchor, n_anchor = sum(cs$is_anchor),
    n_rows = extra$n_rows %||% NA_real_, k1 = unname(est["k1"]), k2 = unname(est["k2"]), B = unname(est["B"]), alpha = unname(est["alpha"]),
    beta1 = unname(est["beta1"]), beta1_source = b1_src,
    se_k1 = unname(se["k1"]), se_k2 = unname(se["k2"]), se_B = unname(se["B"]), se_alpha = unname(se["alpha"]),
    kx_threshold = thr, kx_mode_found = thr_found, alpha_cell_sd = stats::sd(cs$alpha_cell[cs$is_anchor], na.rm = TRUE),
    naive_alpha = extra$naive_alpha %||% NA_real_, naive_B = extra$naive_B %||% NA_real_, deviance = extra$deviance %||% NA_real_,
    method = extra$method, states = extra$states %||% NA_character_, external = anchor == "external",
    timestamp = format(Sys.time()), stringsAsFactors = FALSE)
  if (verbose) cat(sprintf("[%s] anchor=%s | %d anchor cells | beta1 (%s) = %.5f | B %.3f (SE %.3f) | alpha %.4f (SE %.4f) | per-cell alpha SD %.3f\n",
    library_id, anchor, calib_row$n_anchor, b1_src, calib_row$beta1, calib_row$B, calib_row$se_B, calib_row$alpha, calib_row$se_alpha, calib_row$alpha_cell_sd))

  # ---- write back ----
  cm <- sp$cell_meta; if (is.null(cm)) cm <- data.frame(cell_id = cn, stringsAsFactors = FALSE)
  cm <- cm[match(cn, cm$cell_id), , drop = FALSE]
  for (v in setdiff(names(cs), "cell_id")) cm[[v]] <- cs[[v]]
  sp$cell_meta <- cm
  sp$params$calibration <- calib_row
  sp$params$calibration_settings <- list(anchor = anchor, genome = genome, amp_ratio = amp_ratio, min_reads = min_reads, max_mapd = max_mapd,
    k_tol = k_tol, half_split = half_split, seed = seed, n_boot = n_boot, B_fixed = B_fixed, regions = regions,
    anchor_cells = cn[cs$is_anchor], version = "splat_calibrate 0.4", timestamp = format(Sys.time()))
  invisible(sp)
}

# ------------------------------------------------------------- anchor rows ----

#' Anchor rows for chrX calibration: masked chrX bins (c = 1) and two-copy-autosome bins (c = 2).
#' @noRd
calib_rows <- function(sp, mask, cells, amp_ratio = 3, k_tol = 0.08, min_chr_bins = 10) {
  bc <- sp$bin_coords; chrom <- .chrom_norm(bc$chrom); L <- as.numeric(sp$params$binsize)
  isx <- chrom == "chrX"; auto <- mask & !isx
  rows <- lapply(cells, function(j) {
    r <- as.numeric(sp$reads[, j]); h <- as.numeric(sp$overlaps[, j])
    tb <- as.numeric(sp$mean_fragment_length[, j]); tb[!is.finite(tb)] <- 0; A <- tb * r * (r - 1) / L
    med <- stats::median(r[auto]); ok <- mask & r <= amp_ratio * med; a <- ok & !isx
    nchr <- tapply(a, chrom, sum); kchr <- tapply(h[a], chrom[a], sum) / tapply(A[a], chrom[a], sum)
    kchr <- kchr[names(nchr)[nchr >= min_chr_bins]]
    keep <- names(kchr)[is.finite(kchr) & abs(kchr - stats::median(kchr, na.rm = TRUE)) <= k_tol]
    sel <- ((ok & isx) | (a & chrom %in% keep)) & r > 0 & !(h > 0 & A == 0)
    data.frame(cell = j, chrom = chrom[sel], r = r[sel], h = h[sel], A = A[sel], is_x = isx[sel],
               n_chr_kept = length(keep), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' Anchor rows from declared states. region: chromosome ("chr13"), arm ("chr9p"), "autosomes",
#' "chrX", or "autosomes_modal" (two-copy-chromosome rule, excluding `exclude` regions).
#' @noRd
known_rows <- function(sp, mask, anchors, amp_ratio = 3, k_tol = 0.08, exclude = NULL, min_chr_bins = 10) {
  bc <- sp$bin_coords; chrom <- .chrom_norm(bc$chrom); cn <- colnames(sp$reads)
  arm <- if (!is.null(bc$arm) && !all(is.na(bc$arm))) paste0(chrom, bc$arm) else chrom
  A_all <- sp$pair_exposure %||% pair_exposure(sp, mask)
  region_sel <- function(reg) {
    reg <- as.character(reg)
    if (reg == "autosomes" || reg == "autosomes_modal") return(!(chrom %in% c("chrX", "chrY")))
    if (reg == "chrX") return(chrom == "chrX")
    if (grepl("[pq]$", reg) && !grepl("^chr[0-9XY]+$", reg)) return(arm == .chrom_norm(reg))
    chrom == .chrom_norm(reg)
  }
  rows <- lapply(seq_len(nrow(anchors)), function(i) {
    j <- match(anchors$cell_id[i], cn); if (is.na(j)) return(NULL)
    r <- as.numeric(sp$reads[, j]); h <- as.numeric(sp$overlaps[, j]); A <- as.numeric(A_all[, j]); A[!is.finite(A)] <- 0
    med <- stats::median(r[mask & chrom != "chrX"])
    sel <- mask & r > 0 & r <= amp_ratio * med & !(h > 0 & A == 0) & region_sel(anchors$region[i])
    if (anchors$region[i] == "autosomes_modal") {
      if (!is.null(exclude)) for (e in exclude) sel <- sel & !region_sel(e)
      nchr <- tapply(sel, chrom, sum); kchr <- tapply(h[sel], chrom[sel], sum) / tapply(A[sel], chrom[sel], sum)
      kchr <- kchr[names(nchr)[nchr >= min_chr_bins]]
      keep <- names(kchr)[is.finite(kchr) & abs(kchr - stats::median(kchr, na.rm = TRUE)) <= k_tol]
      sel <- sel & chrom %in% keep
    }
    if (!any(sel)) return(NULL)
    data.frame(cell = j, r = r[sel], h = h[sel], A = A[sel], c = anchors$copy_number[i])
  })
  do.call(rbind, rows)
}

# ------------------------------------------------------------------- fits ----

#' Fit (k1, k2[, beta1]) on chrX anchor rows. beta1: numeric (fixed) or "free".
#' @noRd
fit_rows <- function(d, beta1 = 0) {
  dx <- d[d$is_x, ]; da <- d[!d$is_x, ]
  X2 <- cbind(AX = d$A * d$is_x, AA = d$A * !d$is_x)
  if (identical(beta1, "free")) { f <- pois_nnls(cbind(r = d$r, X2), d$h); b1 <- f$coef[1]; k1 <- f$coef[2]; k2 <- f$coef[3] }
  else { f <- pois_nnls(X2, d$h, offset = beta1 * d$r); b1 <- beta1; k1 <- f$coef[1]; k2 <- f$coef[2] }
  B <- 2 * k2 - k1; alpha <- k1 / B
  kx_n <- sum(dx$h) / sum(dx$A); ka_n <- sum(da$h) / sum(da$A)
  c(beta1 = unname(b1), k1 = unname(k1), k2 = unname(k2), B = unname(B), alpha = unname(alpha),
    beta1_share_X = unname(b1) * sum(dx$r) / sum(dx$h),
    naive_kX = kx_n, naive_k2 = ka_n, naive_B = 2 * ka_n - kx_n, naive_alpha = kx_n / (2 * ka_n - kx_n),
    n_rows = nrow(d), n_rows_X = nrow(dx), deviance = f$deviance)
}

#' Fit the ladder on declared-state rows (column c). Returns est = c(k1, k2, B, alpha, beta1).
#' @noRd
fit_known <- function(d, beta1 = 0, B_fixed = NULL) {
  states <- sort(unique(d$c)); X <- sapply(states, function(cc) d$A * (d$c == cc)); if (is.null(dim(X))) X <- matrix(X, ncol = 1)
  f <- pois_nnls(X, d$h, offset = beta1 * d$r); k <- f$coef; names(k) <- paste0("k", states)
  if (length(k) >= 2) { M <- cbind(1, -1 / states); b <- qr.coef(qr(M), k); B <- unname(b[1]); alpha <- 1 - unname(b[2] / b[1]) }
  else { if (is.null(B_fixed)) stop("One known state only: supply B_fixed."); B <- B_fixed; alpha <- unname(1 - states * (B_fixed - k) / B_fixed) }
  k1 <- if (1 %in% states) unname(k[paste0("k", 1)]) else NA_real_; k2 <- if (2 %in% states) unname(k[paste0("k", 2)]) else NA_real_
  list(est = c(k1 = k1, k2 = k2, B = B, alpha = alpha, beta1 = beta1), k = k, states = states, deviance = f$deviance)
}

bootstrap_cells <- function(d, beta1 = 0, n_boot = 200, seed = 1) {
  set.seed(seed); cells <- unique(d$cell); idx <- split(seq_len(nrow(d)), d$cell)
  reps <- replicate(n_boot, { s <- sample(cells, replace = TRUE)
    fit_rows(d[unlist(idx[as.character(s)]), ], beta1)[c("beta1", "k1", "k2", "B", "alpha")] })
  apply(reps, 1, stats::sd)
}

# ------------------------------------------------------------ diagnostics ----

#' chrX overlap ratio by depth decile, raw and after removing beta1 r (diagnostic for beta1)
#' @param d anchor rows from \code{calib_rows()}.
#' @param beta1 the per-read term to subtract.
#' @export
depth_check <- function(d, beta1) {
  dx <- d[d$is_x & d$r > 1, ]
  dx$dec <- cut(dx$r, breaks = unique(stats::quantile(dx$r, probs = seq(0, 1, 0.1))), include.lowest = TRUE)
  ag <- do.call(rbind, lapply(split(dx, dx$dec), function(z) data.frame(depth_med = stats::median(z$r), n = nrow(z),
    k_raw = sum(z$h) / sum(z$A), k_minus_lin = (sum(z$h) - beta1 * sum(z$r)) / sum(z$A))))
  rownames(ag) <- NULL; ag
}

#' Deviance profile over fixed beta1 values (chrX anchor rows)
#'
#' beta1 is not identifiable from bin counts; this shows how flat the profile is.
#' @param d anchor rows from \code{calib_rows()}.
#' @param grid beta1 values to profile.
#' @export
beta1_profile <- function(d, grid = seq(0, 0.003, by = 0.00025)) {
  do.call(rbind, lapply(grid, function(b1) { f <- fit_rows(d, b1)
    data.frame(beta1 = b1, k1 = f["k1"], k2 = f["k2"], B = f["B"], alpha = f["alpha"], deviance = f["deviance"]) }))
}
