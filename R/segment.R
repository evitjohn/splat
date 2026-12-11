################################################################################
# R/segment.R
#
# splat_segment()  -- per-cell (or per-group) segmentation behind one interface:
#
#   method = "pcf"       exact penalised least squares per cell (Nilsen et al. 2012),
#                        dynamic programme, no package. Default.
#   method = "cbs"       circular binary segmentation (DNAcopy).
#   method = "multipcf"  joint PCF: one breakpoint set shared by all cells of a group
#                        (cost summed over cells). Use only within a clone/cluster
#                        (`groups` = a cell_meta column, e.g. "cluster"); applied to a
#                        heterogeneous population it forces every cell onto one
#                        breakpoint set.
#
# Signal: `reads` (default "reads_vst") on the SPLAT-masked bins (bin_coords$splat_mask if
# present, else use_bin). Reads-only by default; `overlaps` = an assay name adds a second
# track whose breakpoints are merged with the reads breakpoints (consensus_method).
#
# A cell is never dropped: if its segmentation fails or it has too few usable bins it gets
# one segment per chromosome and cell_meta$segmentation_fallback = TRUE.
#
# Output: sp$segment_id (bins x cells integer; masked-out bins take the nearest segment on
# the same chromosome, as before), sp$segments (per-cell tables), cell_meta$n_segments_seg,
# cell_meta$segmentation_fallback, sp$params$segmentation.
################################################################################

#' Segment all cells of a splat object
#'
#' @param sp splat object after [splat_VS()] (or any assay named in `reads`).
#' @param method "pcf" (default), "cbs" or "multipcf".
#' @param reads assay name for the read track. Default "reads_vst".
#' @param overlaps assay name for an optional second track, or NULL (default: reads only).
#' @param gamma PCF penalty per breakpoint on the standardised track (default 50). For
#'   "multipcf" the penalty per shared breakpoint is `gamma_multi * S / 2` for a group of S cells.
#' @param gamma_multi multiPCF penalty scale (default 25; 10-50 tested).
#' @param kmin minimum segment length in bins for PCF (default 3).
#' @param winsor winsorise single-bin outliers of the standardised track at +/- `winsor` noise SDs around a running
#'   median (5 bins, per chromosome) before PCF (default 3; NA = off).
#' @param alpha,undo_SD,min_width CBS settings (DNAcopy::segment).
#' @param consensus_method,proximity_bp how breakpoints from two tracks are merged
#'   ("weighted" keeps all with a confidence flag; "intersection"; "union").
#' @param groups for "multipcf": name of a cell_meta column defining the groups (NULL = all cells).
#' @param workers parallel workers (forking).
#' @param verbose print per-group progress for multipcf and fallback messages.
#' @return the splat object (see file header).
#' @references Nilsen G et al. (2012) BMC Genomics 13:591. Olshen AB et al. (2004) Biostatistics 5:557.
#' @export
splat_segment <- function(sp, method = c("pcf", "cbs", "multipcf"),
                          reads = "reads_vst", overlaps = NULL,
                          gamma = 50, gamma_multi = 25, kmin = 3L, winsor = 3,
                          alpha = 0.01, undo_SD = 1.0, min_width = 2L,
                          consensus_method = c("weighted", "intersection", "union"), proximity_bp = 1e6,
                          groups = NULL, workers = 1L, verbose = FALSE) {
  method <- match.arg(method); consensus_method <- match.arg(consensus_method)
  if (is.null(reads)) stop("`reads` must name an assay (e.g. \"reads_vst\").")
  if (!reads %in% names(sp)) stop("Assay '", reads, "' not found. Run splat_VS() first.")
  if (!is.null(overlaps) && !overlaps %in% names(sp)) stop("Assay '", overlaps, "' not found.")
  if (method == "cbs" && !requireNamespace("DNAcopy", quietly = TRUE)) stop("Package 'DNAcopy' is required for method = \"cbs\".")
  if (!is.null(overlaps) && method == "multipcf") stop("Dual-track segmentation is not available for multipcf.")

  bc <- sp$bin_coords; chrom <- .chrom_norm(bc$chrom)
  mask <- if (!is.null(bc$splat_mask)) as.logical(bc$splat_mask) else as.logical(bc$use_bin)
  mask[is.na(mask)] <- FALSE
  if (sum(mask) < 50) stop("Fewer than 50 usable bins.")
  cn <- colnames(sp$reads); n <- length(cn)
  X1 <- sp[[reads]]; X2 <- if (!is.null(overlaps)) sp[[overlaps]] else NULL
  chr_levels <- unique(chrom[mask])
  seg_params <- list(gamma = gamma, kmin = kmin, winsor = winsor, alpha = alpha, undo_SD = undo_SD, min_width = min_width,
                     consensus_method = consensus_method, proximity_bp = proximity_bp)

  if (method == "multipcf") {
    grp <- if (is.null(groups)) rep("all", n) else { g <- sp$cell_meta[[groups]]; if (is.null(g)) stop("cell_meta has no column '", groups, "'."); as.character(g) }
    grp[is.na(grp)] <- "NA"
    labels_all <- matrix(NA_integer_, nrow(bc), n)
    for (g in unique(grp)) {
      js <- which(grp == g); S <- length(js)
      Y <- vapply(js, function(j) .seg_track(X1[, j], mask, winsor, chrom), numeric(nrow(bc)))
      if (is.null(dim(Y))) Y <- matrix(Y, ncol = 1)
      pen <- gamma_multi * S / 2
      lab <- rep(NA_integer_, nrow(bc)); off <- 0L
      for (ch in chr_levels) { b <- which(mask & chrom == ch); if (!length(b)) next
        ok <- rowSums(is.finite(Y[b, , drop = FALSE])) == S
        if (sum(ok) < 2 * kmin) { lab[b] <- off + 1L; off <- off + 1L; next }
        s <- rep(NA_integer_, length(b)); s[ok] <- .pcf_chr(Y[b[ok], , drop = FALSE], pen, kmin); s <- .fill_nearest(s)
        lab[b] <- s + off; off <- off + max(s) }
      labels_all[, js] <- lab
      if (verbose) message(sprintf("  multipcf group %s: %d cells, %d segments", g, S, off))
    }
    results <- lapply(seq_len(n), function(j) .segments_from_labels(bc, chrom, mask, labels_all[, j], sp$reads[, j], sp$overlaps[, j], X1[, j]))
  } else {
    one <- function(j) {
      tryCatch({
        y1 <- .seg_track(X1[, j], mask, if (method == "pcf") winsor else NA, chrom)
        lab <- .segment_track(y1, chrom, mask, chr_levels, bc, method, seg_params)
        if (!is.null(X2)) {
          y2 <- .seg_track(X2[, j], mask, if (method == "pcf") winsor else NA, chrom)
          lab2 <- .segment_track(y2, chrom, mask, chr_levels, bc, method, seg_params)
          lab <- .merge_tracks(lab, lab2, bc, chrom, mask, consensus_method, proximity_bp)
        }
        out <- .segments_from_labels(bc, chrom, mask, lab$labels, sp$reads[, j], sp$overlaps[, j], X1[, j])
        if (!is.null(X2)) out$segments$confidence <- lab$confidence[match(out$segments$segment_id, lab$seg_of_conf)]
        out
      }, error = function(e) { if (verbose) message("  cell ", cn[j], ": ", conditionMessage(e), " -> whole-chromosome fallback")
        out <- .segments_from_labels(bc, chrom, mask, NULL, sp$reads[, j], sp$overlaps[, j], X1[, j]); out$fallback <- TRUE; out })
    }
    results <- if (workers > 1L && .Platform$OS.type != "windows") parallel::mclapply(seq_len(n), one, mc.cores = workers) else lapply(seq_len(n), one)
  }

  seg_id <- matrix(NA_integer_, nrow(bc), n, dimnames = list(rownames(sp$reads), cn))
  seg_list <- vector("list", n); names(seg_list) <- cn
  fb <- logical(n); nseg <- integer(n)
  for (j in seq_len(n)) { seg_id[, j] <- results[[j]]$ids; seg_list[[j]] <- results[[j]]$segments
    fb[j] <- isTRUE(results[[j]]$fallback); nseg[j] <- nrow(results[[j]]$segments) }
  sp$segment_id <- seg_id; sp$segments <- seg_list
  sp$cell_meta$n_segments_seg <- nseg; sp$cell_meta$segmentation_fallback <- fb
  sp$params$segmentation <- c(list(method = method, reads_assay = reads, overlaps_assay = overlaps, gamma_multi = gamma_multi,
                                   groups = groups, mask = if (!is.null(bc$splat_mask)) "splat_mask" else "use_bin",
                                   n_fallback = sum(fb), timestamp = Sys.time()), seg_params)
  message(sprintf("splat_segment (%s): %d cells, median %d segments/cell, %d whole-chromosome fallback", method, n, as.integer(stats::median(nseg)), sum(fb)))
  sp
}

# ---------------------------------------------------------------- internals ----

#' Standardised track on masked bins (NA elsewhere), optionally winsorised at +/- w MAD.
#' @noRd
.seg_track <- function(v, mask, winsor, chrom = NULL, k = 5L) {
  y <- as.numeric(v); y[!mask] <- NA; ok <- is.finite(y)
  if (sum(ok) < 10) return(y)
  # scale by the NOISE (MAD of first differences / sqrt 2), not by the spread of the values, which
  # includes the copy-number structure itself and would shrink real jumps in highly rearranged cells
  m <- stats::median(y[ok]); s <- stats::mad(diff(y[ok])) / sqrt(2)
  if (!is.finite(s) || s == 0) s <- stats::sd(y[ok]); if (!is.finite(s) || s == 0) s <- 1
  y <- (y - m) / s
  # Winsorise single-bin outliers against a running median (per chromosome), not against the cell median: clipping
  # around the cell median flattens every level more than `winsor` noise SDs away into one (deep losses with
  # homozygous deletions, high gains with amplifications).
  if (is.finite(winsor)) {
    g <- if (is.null(chrom)) rep(1L, length(y)) else as.integer(factor(chrom))
    for (ch in unique(g[ok])) {
      b <- which(ok & g == ch); if (length(b) < k) next
      med <- as.numeric(stats::runmed(y[b], k, endrule = "median"))
      y[b] <- med + pmin(pmax(y[b] - med, -winsor), winsor)
    }
  }
  y
}

#' Exact PCF on one chromosome. Y: n x S matrix (S = 1 for a single cell). Returns labels 1..K.
#' @noRd
.pcf_chr <- function(Y, gamma, kmin) {
  if (is.null(dim(Y))) Y <- matrix(Y, ncol = 1)
  n <- nrow(Y); S <- ncol(Y); if (n < 2 * kmin) return(rep(1L, n))
  CS <- rbind(0, apply(Y, 2, cumsum)); CS2 <- rbind(0, apply(Y^2, 2, cumsum))
  best <- rep(Inf, n + 1); best[1] <- -gamma; prev <- integer(n + 1)
  for (j in kmin:n) {
    i <- seq_len(j - kmin + 1); i <- i[i == 1 | (i - 1) >= kmin]; i <- i[is.finite(best[i])]
    len <- j - i + 1
    if (S == 1) cost <- (CS2[j + 1, 1] - CS2[i, 1]) - (CS[j + 1, 1] - CS[i, 1])^2 / len
    else { d1 <- matrix(CS[j + 1, ], length(i), S, byrow = TRUE) - CS[i, , drop = FALSE]
           d2 <- matrix(CS2[j + 1, ], length(i), S, byrow = TRUE) - CS2[i, , drop = FALSE]
           cost <- rowSums(d2 - d1^2 / len) }
    tot <- best[i] + gamma + cost; k <- which.min(tot); best[j + 1] <- tot[k]; prev[j + 1] <- i[k]
  }
  seg <- integer(n); j <- n; s <- 0L
  while (j >= 1) { i <- prev[j + 1]; s <- s + 1L; seg[i:j] <- s; j <- i - 1 }
  as.integer(factor(seg, levels = unique(seg)))
}

#' Fill NA labels with the nearest non-NA label (by index).
#' @noRd
.fill_nearest <- function(s) {
  na <- which(is.na(s)); if (!length(na)) return(s); ok <- which(!is.na(s)); if (!length(ok)) return(rep(1L, length(s)))
  s[na] <- s[ok[vapply(na, function(i) which.min(abs(ok - i)), integer(1))]]; s
}

#' Segment one standardised track genome-wide -> list(labels = per-bin segment labels on masked bins).
#' @noRd
.segment_track <- function(y, chrom, mask, chr_levels, bc, method, p) {
  lab <- rep(NA_integer_, length(y)); off <- 0L
  if (sum(is.finite(y[mask])) < 10) stop("fewer than 10 usable bins with a finite signal")
  if (method == "cbs") {
    keep <- mask & is.finite(y)
    if (sum(keep) < 10) stop("fewer than 10 usable bins")
    cna <- DNAcopy::CNA(genomdat = y[keep], chrom = chrom[keep], maploc = (bc$start[keep] + bc$end[keep]) / 2, data.type = "logratio", sampleid = "c")
    out <- DNAcopy::segment(cna, alpha = p$alpha, min.width = p$min_width, undo.splits = "sdundo", undo.SD = p$undo_SD, verbose = 0)$output
    mid <- (bc$start + bc$end) / 2
    for (i in seq_len(nrow(out))) { b <- which(keep & chrom == out$chrom[i] & mid >= out$loc.start[i] & mid <= out$loc.end[i]); lab[b] <- i }
    for (ch in chr_levels) { b <- which(mask & chrom == ch); if (length(b)) lab[b] <- .fill_nearest(lab[b]) }
  } else {
    for (ch in chr_levels) { b <- which(mask & chrom == ch); if (!length(b)) next
      ok <- is.finite(y[b])
      if (sum(ok) < 2 * p$kmin) { lab[b] <- off + 1L; off <- off + 1L; next }
      s <- rep(NA_integer_, length(b)); s[ok] <- .pcf_chr(y[b[ok]], p$gamma, p$kmin); s <- .fill_nearest(s)
      lab[b] <- s + off; off <- off + max(s) }
  }
  list(labels = lab)
}

#' Breakpoint positions (end coordinate of the last bin of each segment, except the last per chromosome).
#' @noRd
.breaks_from_labels <- function(labels, bc, chrom, mask) {
  out <- NULL
  for (ch in unique(chrom[mask])) { b <- which(mask & chrom == ch); l <- labels[b]; if (length(b) < 2) next
    cut <- which(diff(l) != 0); if (length(cut)) out <- rbind(out, data.frame(chrom = ch, position = bc$end[b[cut]], stringsAsFactors = FALSE)) }
  if (is.null(out)) data.frame(chrom = character(0), position = numeric(0), stringsAsFactors = FALSE) else out
}

#' Merge two tracks' breakpoints by proximity and consensus rule; return labels on masked bins.
#' @noRd
.merge_tracks <- function(lab1, lab2, bc, chrom, mask, consensus_method, proximity_bp) {
  b1 <- .breaks_from_labels(lab1$labels, bc, chrom, mask); b1$metric <- rep("reads", nrow(b1))
  b2 <- .breaks_from_labels(lab2$labels, bc, chrom, mask); b2$metric <- rep("overlaps", nrow(b2))
  all <- rbind(b1, b2); merged <- NULL
  for (ch in unique(all$chrom)) { cb <- all[all$chrom == ch, ]; cb <- cb[order(cb$position), ]
    cl <- cumsum(c(1, diff(cb$position) > proximity_bp))
    for (k in unique(cl)) { g <- cb[cl == k, ]; both <- length(unique(g$metric)) == 2
      merged <- rbind(merged, data.frame(chrom = ch, position = stats::median(g$position), confidence = if (both) "high" else "medium", stringsAsFactors = FALSE)) } }
  if (!is.null(merged) && consensus_method == "intersection") merged <- merged[merged$confidence == "high", ]
  labels <- rep(NA_integer_, nrow(bc)); off <- 0L; conf <- character(0); seg_of_conf <- integer(0)
  for (ch in unique(chrom[mask])) { b <- which(mask & chrom == ch); if (!length(b)) next
    pos <- if (is.null(merged)) numeric(0) else merged$position[merged$chrom == ch]
    s <- 1L + findInterval(bc$end[b], sort(pos) + 0.5)
    s <- as.integer(factor(s, levels = unique(s)))
    labels[b] <- s + off
    if (length(pos)) { cf <- merged$confidence[merged$chrom == ch][order(pos)]; conf <- c(conf, cf); seg_of_conf <- c(seg_of_conf, off + seq_along(cf)) }
    off <- off + max(s) }
  list(labels = labels, confidence = conf, seg_of_conf = seg_of_conf)
}

#' Build the per-cell segment table and the full-length segment_id vector from labels on masked bins.
#' labels = NULL -> one segment per chromosome (fallback).
#' @noRd
.segments_from_labels <- function(bc, chrom, mask, labels, r, h, track) {
  if (is.null(labels)) { labels <- rep(NA_integer_, nrow(bc)); labels[mask] <- as.integer(factor(chrom[mask], levels = unique(chrom[mask]))) }
  ids <- labels
  for (ch in unique(chrom)) { b <- which(chrom == ch); if (all(is.na(ids[b]))) next; ids[b] <- .fill_nearest(ids[b]) }   # masked-out bins -> nearest segment
  f <- factor(labels[mask], levels = unique(labels[mask])); b <- which(mask)
  seg <- data.frame(segment_id = as.integer(levels(f)), chrom = as.character(tapply(chrom[b], f, `[`, 1)),
                    start = as.numeric(tapply(bc$start[b], f, min)), end = as.numeric(tapply(bc$end[b], f, max)),
                    num_bins = as.integer(tapply(b, f, length)), stringsAsFactors = FALSE)
  seg$D_seg <- seg$end - seg$start + 1
  seg$r_seg <- as.numeric(tapply(as.numeric(r)[b], f, sum)); seg$h_seg <- as.numeric(tapply(as.numeric(h)[b], f, sum))
  seg$seg_mean <- as.numeric(tapply(as.numeric(track)[b], f, mean, na.rm = TRUE))
  list(segments = seg, ids = ids, fallback = FALSE)
}
