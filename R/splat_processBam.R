#' Batch-process BAM files into a splat object
#'
#' @param bam_file_list Character vector of BAM file paths.
#' @param genome    Character. Genome build label (default `"hg38"`).
#' @param binsize   Integer. Bin size in bp (default 500000).
#' @param mapq      Integer. Minimum MAPQ (default 30).
#' @param max_isize Integer. Maximum insert size (default 1000).
#' @param tn5_trim  Integer. Tn5 trim (default 10).
#' @param workers   Integer. Parallel workers via mclapply (default 1).
#'
#' @return A [splat] object.
#' @export
splat_processBam <- function(bam_file_list,
                             genome    = "hg38",
                             binsize   = 500000L,
                             mapq      = 30L,
                             max_isize = 1000L,
                             tn5_trim  = 10L,
                             workers   = 1L) {

  bam_file_list <- as.character(bam_file_list)
  n <- length(bam_file_list)
  if (n == 0L) stop("bam_file_list is empty.")

  missing <- !file.exists(bam_file_list)
  if (any(missing)) {
    warning(sum(missing), " BAM file(s) not found — skipping.", call. = FALSE)
    bam_file_list <- bam_file_list[!missing]
    n <- length(bam_file_list)
  }
  if (n == 0L) stop("No valid BAM files remaining.")

  cell_ids <- tools::file_path_sans_ext(basename(bam_file_list))
  if (anyDuplicated(cell_ids))
    stop("Duplicate cell IDs from filenames.")

  binsize   <- as.integer(binsize)
  mapq      <- as.integer(mapq)
  max_isize <- as.integer(max_isize)
  tn5_trim  <- as.integer(tn5_trim)
  workers   <- min(as.integer(workers), n)

  message(sprintf("splat: processing %d cells (workers=%d, binsize=%d, mapq=%d)",
                  n, workers, binsize, mapq))
  t0 <- proc.time()

  safe_process <- function(i) {
    tryCatch({
      res <- process_bam_file(bam_file_list[i], binsize, mapq,
                              max_isize, tn5_trim)
      df  <- bam_to_df(res)
      list(cell_id = cell_ids[i], status = "ok", df = df, error = NA_character_)
    }, error = function(e) {
      list(cell_id = cell_ids[i], status = "failed", df = NULL,
           error = conditionMessage(e))
    })
  }

  if (workers > 1L) {
    results <- parallel::mclapply(seq_len(n), safe_process,
                                  mc.cores = workers, mc.preschedule = TRUE)
  } else {
    results <- lapply(seq_len(n), function(i) {
      if (n > 1L && i %% max(1L, n %/% 20L) == 0L)
        message(sprintf("  [%d / %d]", i, n))
      safe_process(i)
    })
  }

  elapsed <- (proc.time() - t0)["elapsed"]
  message(sprintf("splat: finished in %.1fs", elapsed))

  statuses <- vapply(results, `[[`, character(1), "status")
  ok_idx   <- which(statuses == "ok")
  fail_idx <- which(statuses == "failed")

  for (fi in fail_idx)
    warning(sprintf("Cell '%s' failed: %s",
                    results[[fi]]$cell_id, results[[fi]]$error), call. = FALSE)
  if (length(ok_idx) == 0L)
    stop("All cells failed.")

  message(sprintf("splat: %d cells passed, %d failed",
                  length(ok_idx), length(fail_idx)))

  ref_df <- results[[ok_idx[1]]]$df
  bin_coords <- data.frame(chrom = ref_df$chrom, start = ref_df$start,
                           end = ref_df$end, chrlen = ref_df$chrlen,
                           stringsAsFactors = FALSE)
  nbins <- nrow(bin_coords)
  ncells_ok <- length(ok_idx)

  reads_mat    <- matrix(NA_real_, nbins, ncells_ok)
  overlaps_mat <- matrix(NA_real_, nbins, ncells_ok)
  maxov_mat    <- matrix(NA_real_, nbins, ncells_ok)
  isize_mat    <- matrix(NA_real_, nbins, ncells_ok)
  ok_cids <- character(ncells_ok)
  ok_bams <- character(ncells_ok)
  ok_nrd  <- numeric(ncells_ok)
  ok_nov  <- numeric(ncells_ok)
  ok_mis  <- numeric(ncells_ok)

  col <- 0L
  for (i in ok_idx) {
    col <- col + 1L
    df_i <- results[[i]]$df
    if (nrow(df_i) != nbins) {
      warning(sprintf("Cell '%s' bin mismatch — dropping.",
                      results[[i]]$cell_id), call. = FALSE)
      ok_cids[col] <- NA_character_; next
    }
    reads_mat[, col]    <- df_i$read_counts
    overlaps_mat[, col] <- df_i$overlaps
    maxov_mat[, col]    <- df_i$max_overlaps
    isize_mat[, col]    <- df_i$mean_isize
    ok_cids[col] <- results[[i]]$cell_id
    ok_bams[col] <- bam_file_list[i]
    ok_nrd[col]  <- sum(df_i$read_counts, na.rm = TRUE)
    ok_nov[col]  <- sum(df_i$overlaps, na.rm = TRUE)
    ok_mis[col]  <- median(df_i$mean_isize, na.rm = TRUE)
  }

  keep <- !is.na(ok_cids)
  if (sum(keep) == 0L) stop("No cells with matching bin coordinates.")

  cids <- ok_cids[keep]
  colnames(reads_mat) <- colnames(overlaps_mat) <- cids
  colnames(maxov_mat) <- colnames(isize_mat)    <- cids

  new_splat(
    reads = reads_mat[, keep, drop = FALSE],
    overlaps = overlaps_mat[, keep, drop = FALSE],
    max_overlaps = maxov_mat[, keep, drop = FALSE],
    mean_isize = isize_mat[, keep, drop = FALSE],
    bin_coords = bin_coords,
    cell_meta = data.frame(cell_id = cids, bam_path = ok_bams[keep],
                           n_reads = ok_nrd[keep], n_overlaps = ok_nov[keep],
                           median_isize = ok_mis[keep],
                           stringsAsFactors = FALSE),
    params = list(genome = genome, binsize = binsize, mapq = mapq,
                  max_isize = max_isize, tn5_trim = tn5_trim,
                  workers = workers, n_input = n,
                  n_failed = length(fail_idx), timestamp = Sys.time())
  )
}
