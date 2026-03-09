#' Batch-process BAM files into a splat object
#'
#' The main entry point for SPLAT signal extraction. Takes a vector of BAM
#' file paths, processes them in parallel using [parallel::mclapply()],
#' and assembles the results into an S3 [splat] object.
#'
#' Failed cells are dropped from the object and logged as warnings.
#'
#' @param bam_file_list Character vector of BAM file paths. Each file must
#'   have an accompanying `.bai` index.
#' @param genome    Character. Genome build label stored in `params`
#'                  (e.g. `"hg38"`, `"GRCh37"`). Default `"hg38"`.
#' @param binsize   Integer. Bin size in base-pairs (default 500000).
#' @param mapq      Integer. Minimum mapping quality (default 30).
#' @param max_isize Integer. Maximum insert size (default 1000).
#' @param tn5_trim  Integer. Tn5 offset trim (default 10).
#' @param workers   Integer. Number of parallel workers (default 1 =
#'   sequential). Uses [parallel::mclapply()] when > 1.
#'
#' @return A [splat] object containing signal matrices (bins x cells),
#'   bin coordinates, cell metadata, and run parameters.
#'
#' @details
#' **Parallelism.** When `workers > 1`, processing uses `mclapply` (fork-based).
#' This works on macOS and Linux with no extra dependencies. On Windows,
#' `mclapply` falls back to sequential — set `workers = 1` or use WSL.
#'
#' Each worker loads one BAM at a time via htslib, so peak memory is
#' approximately `workers * (memory per BAM)`.
#'
#' **Error handling.** If a cell fails (corrupt BAM, missing index, etc.),
#' it is dropped from the output and a warning is issued. Processing
#' continues for all remaining cells.
#'
#' @examples
#' \dontrun{
#' bams <- list.files("GBMbams/", "\\.bam$", full.names = TRUE)
#' sp   <- splat_processBam(bams, genome = "hg38", workers = 8)
#' sp
#' summary(sp)
#'
#' # Or pass a directory:
#' bams <- Sys.glob("GBMbams/*.bam")
#' sp   <- splat_processBam(bams, workers = 4)
#' }
#'
#' @export
splat_processBam <- function(bam_file_list,
                             genome    = "hg38",
                             binsize   = 500000L,
                             mapq      = 30L,
                             max_isize = 1000L,
                             tn5_trim  = 10L,
                             workers   = 1L) {

  # ---- validate inputs ------------------------------------------------------
  bam_file_list <- as.character(bam_file_list)
  n <- length(bam_file_list)
  if (n == 0L) stop("bam_file_list is empty.")

  missing <- !file.exists(bam_file_list)
  if (any(missing)) {
    warning(sum(missing), " BAM file(s) not found — skipping:\n  ",
            paste(head(bam_file_list[missing], 5), collapse = "\n  "),
            if (sum(missing) > 5) sprintf("\n  ... and %d more",
                                          sum(missing) - 5),
            call. = FALSE)
    bam_file_list <- bam_file_list[!missing]
    n <- length(bam_file_list)
  }
  if (n == 0L) stop("No valid BAM files remaining.")

  # ---- derive cell IDs from filenames ---------------------------------------
  cell_ids <- tools::file_path_sans_ext(basename(bam_file_list))
  if (anyDuplicated(cell_ids)) {
    stop("Duplicate cell IDs from filenames. Rename BAM files to be unique.")
  }

  binsize   <- as.integer(binsize)
  mapq      <- as.integer(mapq)
  max_isize <- as.integer(max_isize)
  tn5_trim  <- as.integer(tn5_trim)
  workers   <- min(as.integer(workers), n)

  message(sprintf("splat: processing %d cells (workers=%d, binsize=%d, mapq=%d)",
                  n, workers, binsize, mapq))
  t0 <- proc.time()

  # ---- process cells --------------------------------------------------------
  # Wrapper that catches errors per cell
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
                                  mc.cores = workers,
                                  mc.preschedule = TRUE)
  } else {
    results <- lapply(seq_len(n), function(i) {
      if (n > 1L && i %% max(1L, n %/% 20L) == 0L) {
        message(sprintf("  [%d / %d]", i, n))
      }
      safe_process(i)
    })
  }

  elapsed <- (proc.time() - t0)["elapsed"]
  message(sprintf("splat: finished in %.1fs", elapsed))

  # ---- handle failures ------------------------------------------------------
  statuses <- vapply(results, `[[`, character(1), "status")
  ok_idx   <- which(statuses == "ok")
  fail_idx <- which(statuses == "failed")

  if (length(fail_idx) > 0L) {
    for (fi in fail_idx) {
      warning(sprintf("Cell '%s' failed: %s",
                      results[[fi]]$cell_id, results[[fi]]$error),
              call. = FALSE)
    }
  }
  if (length(ok_idx) == 0L) {
    stop("All cells failed. Check BAM files and parameters.")
  }

  message(sprintf("splat: %d cells passed, %d failed",
                  length(ok_idx), length(fail_idx)))

  # ---- build bin_coords from first successful cell --------------------------
  ref_df <- results[[ok_idx[1]]]$df
  bin_coords <- data.frame(
    chrom  = ref_df$chrom,
    start  = ref_df$start,
    end    = ref_df$end,
    chrlen = ref_df$chrlen,
    stringsAsFactors = FALSE
  )
  nbins <- nrow(bin_coords)

  # ---- assemble matrices (bins x passed cells) ------------------------------
  ncells_ok <- length(ok_idx)

  reads_mat    <- matrix(NA_real_, nrow = nbins, ncol = ncells_ok)
  overlaps_mat <- matrix(NA_real_, nrow = nbins, ncol = ncells_ok)
  maxov_mat    <- matrix(NA_real_, nrow = nbins, ncol = ncells_ok)
  isize_mat    <- matrix(NA_real_, nrow = nbins, ncol = ncells_ok)

  ok_cell_ids     <- character(ncells_ok)
  ok_bam_paths    <- character(ncells_ok)
  ok_n_reads      <- numeric(ncells_ok)
  ok_n_overlaps   <- numeric(ncells_ok)
  ok_median_isize <- numeric(ncells_ok)

  col <- 0L
  for (i in ok_idx) {
    col <- col + 1L
    df_i <- results[[i]]$df

    # check bin count matches reference
    if (nrow(df_i) != nbins) {
      warning(sprintf("Cell '%s' has %d bins (expected %d) — dropping.",
                      results[[i]]$cell_id, nrow(df_i), nbins),
              call. = FALSE)
      # mark for removal
      ok_cell_ids[col] <- NA_character_
      next
    }

    reads_mat[, col]    <- df_i$read_counts
    overlaps_mat[, col] <- df_i$overlaps
    maxov_mat[, col]    <- df_i$max_overlaps
    isize_mat[, col]    <- df_i$mean_isize

    ok_cell_ids[col]     <- results[[i]]$cell_id
    ok_bam_paths[col]    <- bam_file_list[i]
    ok_n_reads[col]      <- sum(df_i$read_counts, na.rm = TRUE)
    ok_n_overlaps[col]   <- sum(df_i$overlaps, na.rm = TRUE)
    ok_median_isize[col] <- median(df_i$mean_isize, na.rm = TRUE)
  }

  # Drop any bin-mismatch cells
  keep <- !is.na(ok_cell_ids)
  if (sum(keep) == 0L) stop("No cells with matching bin coordinates.")

  reads_mat    <- reads_mat[, keep, drop = FALSE]
  overlaps_mat <- overlaps_mat[, keep, drop = FALSE]
  maxov_mat    <- maxov_mat[, keep, drop = FALSE]
  isize_mat    <- isize_mat[, keep, drop = FALSE]

  cids <- ok_cell_ids[keep]
  colnames(reads_mat)    <- cids
  colnames(overlaps_mat) <- cids
  colnames(maxov_mat)    <- cids
  colnames(isize_mat)    <- cids

  # ---- cell_meta ------------------------------------------------------------
  cell_meta <- data.frame(
    cell_id      = cids,
    bam_path     = ok_bam_paths[keep],
    n_reads      = ok_n_reads[keep],
    n_overlaps   = ok_n_overlaps[keep],
    median_isize = ok_median_isize[keep],
    stringsAsFactors = FALSE
  )

  # ---- params ---------------------------------------------------------------
  params <- list(
    genome    = genome,
    binsize   = binsize,
    mapq      = mapq,
    max_isize = max_isize,
    tn5_trim  = tn5_trim,
    workers   = workers,
    n_input   = length(bam_file_list),
    n_failed  = length(fail_idx),
    timestamp = Sys.time()
  )

  # ---- construct splat object -----------------------------------------------
  new_splat(
    reads        = reads_mat,
    overlaps     = overlaps_mat,
    max_overlaps = maxov_mat,
    mean_isize   = isize_mat,
    bin_coords   = bin_coords,
    cell_meta    = cell_meta,
    params       = params
  )
}
