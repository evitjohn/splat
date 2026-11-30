#' Batch-process BAM files into a splat object
#'
#' Processes each BAM with [process_bam_r()] and assembles the per-cell matrices. See that
#' function for the filter order. New in 0.4: the mate's MAPQ is checked (\code{mate_mapq}),
#' near-duplicates are counted per bin (\code{near_dup_same}, \code{near_dup_opp} matrices) and
#' turned into the per-cell near-duplicate rate \code{cell_meta$beta1_cell = (same - opp) / reads},
#' which [splat_calibrate()] and [runSplat()] use for beta1 when present.
#'
#' @param bam_file_list character vector of BAM paths (indexed, coordinate-sorted, paired-end).
#' @param genome "hg38" (chr-prefixed names) or "hg19" (unprefixed).
#' @param binsize,mapq,max_isize,tn5_trim,min_fragment_length,max_fragment_length as in [process_bam_r()].
#' @param mate_mapq minimum MAPQ of the mate (NULL = unchecked). Default 30.
#' @param pair_window extra bp beyond max_isize kept in the mate-pairing window. Default 1000.
#' @param near_dup_window,near_dup_filter near-duplicate test width (bp) and whether to remove them.
#' @param workers parallel workers (mclapply).
#' @return a \code{splat} object. cell_meta: cell_id, bam_path, n_reads, n_overlaps, median_fragment_length,
#'   n_shadows, shadow_frac, n_candidates, mate_low_mapq, mate_missing, mate_fail_frac,
#'   near_dup_same, near_dup_opp, near_dup_removed, beta1_cell. Matrices: reads, overlaps,
#'   max_overlaps, mean_fragment_length, t_eff, shadow_counts, near_dup_same, near_dup_opp.
#' @export
splat_processBam <- function(bam_file_list, genome = "hg38", binsize = 1e6L, mapq = 30L, max_isize = 600L, tn5_trim = 10L,
                             min_fragment_length = 50L, max_fragment_length = 600L,
                             mate_mapq = 30L, pair_window = 1000L, near_dup_window = 2L, near_dup_filter = FALSE, workers = 1L) {
  bam_file_list <- as.character(bam_file_list); n <- length(bam_file_list)
  if (n == 0L) stop("bam_file_list is empty.")
  missing_bams <- !file.exists(bam_file_list)
  if (any(missing_bams)) { warning(sum(missing_bams), " BAM file(s) not found - skipping.", call. = FALSE); bam_file_list <- bam_file_list[!missing_bams]; n <- length(bam_file_list) }
  if (n == 0L) stop("No valid BAM files remaining.")
  cell_ids <- tools::file_path_sans_ext(basename(bam_file_list))
  if (anyDuplicated(cell_ids)) stop("Duplicate cell IDs from BAM filenames.")
  binsize <- as.integer(binsize); mapq <- as.integer(mapq); max_isize <- as.integer(max_isize); tn5_trim <- as.integer(tn5_trim)
  min_fragment_length <- as.integer(min_fragment_length); max_fragment_length <- as.integer(max_fragment_length); workers <- min(as.integer(workers), n)
  if (max_fragment_length <= min_fragment_length) stop("max_fragment_length must be > min_fragment_length")
  chroms <- .build_chroms(genome)
  mm <- if (is.null(mate_mapq)) -1L else as.integer(mate_mapq)
  message(sprintf("splat: processing %d cells (workers=%d, genome=%s, binsize=%d, mapq=%d, mate_mapq=%s, frag=[%d,%d]bp, tn5_trim=%dbp, near_dup w=%d%s)",
                  n, workers, genome, binsize, mapq, if (mm < 0) "off" else mm, min_fragment_length, max_fragment_length, tn5_trim, near_dup_window, if (near_dup_filter) " filtered" else ""))
  t0 <- proc.time()
  safe_process <- function(i) {
    tryCatch({
      res <- process_bam_file(bam_file_list[i], binsize, mapq, max_isize, tn5_trim, min_fragment_length, max_fragment_length, chroms,
                              mm, as.integer(pair_window), as.integer(near_dup_window), isTRUE(near_dup_filter))
      df <- bam_to_df(res)
      if (is.null(df) || nrow(df) == 0L)
        stop("No fragments returned after filtering. Check: (1) genome='", genome, "' matches the BAM chromosome naming; ",
             "(2) fragment-length filters [", min_fragment_length, ",", max_fragment_length, "] bp; (3) the BAM index is current.")
      list(cell_id = cell_ids[i], status = "ok", df = df, error = NA_character_)
    }, error = function(e) list(cell_id = cell_ids[i], status = "failed", df = NULL, error = conditionMessage(e)))
  }
  results <- if (workers > 1L) parallel::mclapply(seq_len(n), safe_process, mc.cores = workers, mc.preschedule = TRUE)
             else lapply(seq_len(n), function(i) { if (n > 1L && i %% max(1L, n %/% 20L) == 0L) message(sprintf("  [%d / %d]", i, n)); safe_process(i) })
  message(sprintf("splat: finished in %.1fs", (proc.time() - t0)["elapsed"]))

  statuses <- vapply(results, `[[`, character(1L), "status"); ok_idx <- which(statuses == "ok"); fail_idx <- which(statuses == "failed")
  for (fi in fail_idx) warning(sprintf("Cell '%s' failed: %s", results[[fi]]$cell_id, results[[fi]]$error), call. = FALSE)
  if (length(ok_idx) == 0L) stop("All cells failed.")
  message(sprintf("splat: %d cells passed, %d failed", length(ok_idx), length(fail_idx)))

  ref_df <- results[[ok_idx[1L]]]$df
  bin_coords <- data.frame(chrom = ref_df$chrom, start = ref_df$start, end = ref_df$end, chrlen = ref_df$chrlen, stringsAsFactors = FALSE)
  nbins <- nrow(bin_coords)
  mats <- c("read_counts", "overlaps", "max_overlaps", "mean_fragment_length", "t_eff", "shadow_counts", "near_dup_same", "near_dup_opp")
  M <- lapply(mats, function(v) matrix(NA_real_, nbins, length(ok_idx))); names(M) <- mats
  meta <- list(); keep <- rep(TRUE, length(ok_idx))
  for (k in seq_along(ok_idx)) {
    df_i <- results[[ok_idx[k]]]$df
    if (nrow(df_i) != nbins) { warning(sprintf("Cell '%s' has %d bins but reference has %d - dropping.", results[[ok_idx[k]]]$cell_id, nrow(df_i), nbins), call. = FALSE); keep[k] <- FALSE; next }
    for (v in mats) M[[v]][, k] <- df_i[[v]]
    chr1 <- !duplicated(df_i$chrom)                      # per-chromosome counters are repeated on every bin row
    nr <- sum(df_i$read_counts, na.rm = TRUE); nds <- sum(df_i$near_dup_same, na.rm = TRUE); ndo <- sum(df_i$near_dup_opp, na.rm = TRUE)
    ncand <- sum(df_i$n_candidates[chr1], na.rm = TRUE); nlow <- sum(df_i$mate_low_mapq[chr1], na.rm = TRUE); nmiss <- sum(df_i$mate_missing[chr1], na.rm = TRUE)
    meta[[k]] <- data.frame(cell_id = results[[ok_idx[k]]]$cell_id, bam_path = bam_file_list[ok_idx[k]], n_reads = nr,
      n_overlaps = sum(df_i$overlaps, na.rm = TRUE), median_fragment_length = stats::median(df_i$mean_fragment_length, na.rm = TRUE),
      n_shadows = sum(df_i$shadow_counts, na.rm = TRUE), n_candidates = ncand, mate_low_mapq = nlow, mate_missing = nmiss,
      mate_fail_frac = if (ncand > 0) (nlow + nmiss) / ncand else NA_real_,
      near_dup_same = nds, near_dup_opp = ndo, near_dup_removed = sum(df_i$near_dup_removed, na.rm = TRUE),
      beta1_cell = if (near_dup_filter) 0 else if (nr > 0) max(0, nds - ndo) / nr else NA_real_, stringsAsFactors = FALSE)
  }
  if (!any(keep)) stop("No cells with matching bin coordinates.")
  cm <- do.call(rbind, meta[keep]); rownames(cm) <- NULL
  cm$shadow_frac <- ifelse(cm$n_reads + cm$n_shadows > 0, cm$n_shadows / (cm$n_reads + cm$n_shadows), NA_real_)
  for (v in mats) { M[[v]] <- M[[v]][, keep, drop = FALSE]; colnames(M[[v]]) <- cm$cell_id }
  sp <- new_splat(reads = M$read_counts, overlaps = M$overlaps, max_overlaps = M$max_overlaps, mean_fragment_length = M$mean_fragment_length,
                  t_eff = M$t_eff, shadow_counts = M$shadow_counts, bin_coords = bin_coords, cell_meta = cm,
                  params = list(genome = genome, binsize = binsize, mapq = mapq, mate_mapq = if (mm < 0) NA_integer_ else mm, pair_window = as.integer(pair_window),
                                max_isize = max_isize, tn5_trim = tn5_trim, min_fragment_length = min_fragment_length, max_fragment_length = max_fragment_length,
                                near_dup_window = as.integer(near_dup_window), near_dup_filter = isTRUE(near_dup_filter),
                                workers = workers, n_input = n, n_failed = length(fail_idx), version = "splat_processBam 0.4", timestamp = Sys.time()))
  sp$near_dup_same <- M$near_dup_same; sp$near_dup_opp <- M$near_dup_opp
  sp
}

#' Per-bin cross-cell overlap ratio for a library (empirical production scale k_cross)
#'
#' Pools the fragments of the chosen cells bin by bin and counts the overlapping pairs whose
#' members come from two different cells; divides by the independent-placement expectation
#' mean_t * (sum_n^2 - sum_n2) / L. Equals 1 for a perfectly behaved bin; bins with paralogous
#' sequence, mappability or GC problems deviate, so it is the data-driven hotspot screen and the
#' per-bin correction A_b / k_cross_b. Needs >= 2 cells; ~100 cells are plenty. Re-reads the BAMs
#' (one pass per BAM per chromosome), so run it once and keep the object.
#'
#' @param sp splat object from [splat_processBam()] (needs cell_meta$bam_path).
#' @param cells cells to pool (default: up to `max_cells` cells with the most reads).
#' @param max_cells cap on the number of cells pooled. Default 100.
#' @param workers parallel workers over chromosomes.
#' @return the object with bin_coords$cross_overlaps, cross_sum_n, cross_sum_n2, cross_mean_t, k_cross,
#'   and sp$params$cross_k (settings, cells used).
#' @export
splat_crossK <- function(sp, cells = NULL, max_cells = 100L, workers = 1L) {
  cm <- sp$cell_meta; if (is.null(cm$bam_path)) stop("cell_meta has no bam_path.")
  if (is.null(cells)) { o <- order(-cm$n_reads); cells <- cm$cell_id[o][seq_len(min(max_cells, nrow(cm)))] }
  j <- .resolve_cells(sp, cells); bams <- cm$bam_path[j]
  if (length(bams) < 2) stop("Need at least two cells.")
  p <- sp$params; chroms <- unique(as.character(sp$bin_coords$chrom)); L <- as.numeric(p$binsize)
  mm <- if (is.null(p$mate_mapq) || is.na(p$mate_mapq)) -1L else as.integer(p$mate_mapq)
  bam_names <- .build_chroms(p$genome %||% "hg38"); names(bam_names) <- .chrom_norm(bam_names)   # bin_coords are chr-prefixed; the BAM may not be
  one <- function(ch) { bn <- unname(bam_names[.chrom_norm(ch)]); if (is.na(bn)) return(NULL)
    pooled_cross_overlaps(bams, as.integer(p$binsize), as.integer(p$mapq), as.integer(p$max_isize), as.integer(p$tn5_trim),
            as.integer(p$min_fragment_length), as.integer(p$max_fragment_length), bn, mm, as.integer(p$pair_window %||% 1000L),
            as.integer(p$near_dup_window %||% 2L), isTRUE(p$near_dup_filter))[[bn]] }
  res <- if (workers > 1L) parallel::mclapply(chroms, one, mc.cores = workers) else lapply(chroms, one); names(res) <- chroms
  bc <- sp$bin_coords; for (v in c("cross_overlaps", "cross_sum_n", "cross_sum_n2", "cross_mean_t", "k_cross")) bc[[v]] <- NA_real_
  for (ch in chroms) { z <- res[[ch]]; if (is.null(z)) next; b <- which(as.character(bc$chrom) == ch)
    i <- match(bc$start[b], as.integer(sub(":.*", "", z$bin_labels)))
    bc$cross_overlaps[b] <- z$cross_overlaps[i]; bc$cross_sum_n[b] <- z$sum_n[i]; bc$cross_sum_n2[b] <- z$sum_n2[i]; bc$cross_mean_t[b] <- z$mean_fragment_length[i]
    expct <- z$mean_fragment_length[i] * (z$sum_n[i]^2 - z$sum_n2[i]) / L
    bc$k_cross[b] <- ifelse(is.finite(expct) & expct > 0, z$cross_overlaps[i] / expct, NA_real_) }
  sp$bin_coords <- bc
  sp$params$cross_k <- list(cells = cm$cell_id[j], n_cells = length(j), timestamp = Sys.time())
  message(sprintf("splat_crossK: %d cells pooled; k_cross median %.3f (IQR %.3f-%.3f) over %d bins with >= 100 fragments",
                  length(j), stats::median(bc$k_cross[bc$cross_sum_n >= 100], na.rm = TRUE), stats::quantile(bc$k_cross[bc$cross_sum_n >= 100], 0.25, na.rm = TRUE),
                  stats::quantile(bc$k_cross[bc$cross_sum_n >= 100], 0.75, na.rm = TRUE), sum(bc$cross_sum_n >= 100, na.rm = TRUE)))
  invisible(sp)
}
