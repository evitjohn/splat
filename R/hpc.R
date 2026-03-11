#' Collect per-cell CSV files into a splat object
#'
#' Reads CSV files produced by the Snakemake workflow (or any per-cell
#' processing that outputs `bam_to_df()`-format CSVs) and assembles a
#' [splat] object. Failed or malformed files are dropped with warnings.
#'
#' Each CSV must have columns: `chrom`, `bin_label`, `start`, `end`,
#' `read_counts`, `overlaps`, `max_overlaps`, `mean_isize`, `chrlen`.
#'
#' @param csv_dir  Character. Directory containing `.csv` files (one per cell).
#' @param genome   Character. Genome label (default `"hg38"`).
#' @param binsize  Integer. Bin size used during processing (default 500000).
#' @param mapq     Integer. MAPQ used (default 30).
#' @param max_isize Integer. Max insert size used (default 1000).
#' @param tn5_trim  Integer. Tn5 trim used (default 10).
#'
#' @return A [splat] object.
#'
#' @examples
#' \dontrun{
#' # After Snakemake finishes:
#' sp <- splat_collect("workflow/csv/", genome = "hg38")
#' summary(sp)
#' }
#'
#' @export
splat_collect <- function(csv_dir,
                          genome    = "hg38",
                          binsize   = 500000L,
                          mapq      = 30L,
                          max_isize = 1000L,
                          tn5_trim  = 10L) {

  csv_files <- list.files(csv_dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(csv_files) == 0L) stop("No .csv files found in: ", csv_dir)

  message(sprintf("splat_collect: reading %d CSV files...", length(csv_files)))

  required_cols <- c("chrom", "start", "end", "read_counts",
                     "overlaps", "max_overlaps", "mean_isize", "chrlen")

  results <- lapply(csv_files, function(f) {
    cell_id <- tools::file_path_sans_ext(basename(f))
    tryCatch({
      df <- read.csv(f, stringsAsFactors = FALSE)
      missing_cols <- setdiff(required_cols, names(df))
      if (length(missing_cols) > 0L) {
        stop("missing columns: ", paste(missing_cols, collapse = ", "))
      }
      list(cell_id = cell_id, status = "ok", df = df, error = NA_character_)
    }, error = function(e) {
      list(cell_id = cell_id, status = "failed", df = NULL,
           error = conditionMessage(e))
    })
  })

  statuses <- vapply(results, `[[`, character(1), "status")
  ok_idx   <- which(statuses == "ok")
  fail_idx <- which(statuses == "failed")

  for (fi in fail_idx) {
    warning(sprintf("Cell '%s' failed: %s",
                    results[[fi]]$cell_id, results[[fi]]$error),
            call. = FALSE)
  }
  if (length(ok_idx) == 0L) stop("All cells failed.")

  message(sprintf("splat_collect: %d passed, %d failed",
                  length(ok_idx), length(fail_idx)))

  ref_df <- results[[ok_idx[1]]]$df
  bin_coords <- data.frame(
    chrom  = ref_df$chrom,
    start  = ref_df$start,
    end    = ref_df$end,
    chrlen = ref_df$chrlen,
    stringsAsFactors = FALSE
  )
  nbins <- nrow(bin_coords)
  ncells_ok <- length(ok_idx)

  reads_mat    <- matrix(NA_real_, nbins, ncells_ok)
  overlaps_mat <- matrix(NA_real_, nbins, ncells_ok)
  maxov_mat    <- matrix(NA_real_, nbins, ncells_ok)
  isize_mat    <- matrix(NA_real_, nbins, ncells_ok)

  cids        <- character(ncells_ok)
  n_reads_v   <- numeric(ncells_ok)
  n_ov_v      <- numeric(ncells_ok)
  med_isize_v <- numeric(ncells_ok)

  for (j in seq_along(ok_idx)) {
    i    <- ok_idx[j]
    df_i <- results[[i]]$df

    if (nrow(df_i) != nbins) {
      warning(sprintf("Cell '%s' bin mismatch (%d vs %d) — dropping.",
                      results[[i]]$cell_id, nrow(df_i), nbins), call. = FALSE)
      cids[j] <- NA_character_
      next
    }

    reads_mat[, j]    <- df_i$read_counts
    overlaps_mat[, j] <- df_i$overlaps
    maxov_mat[, j]    <- df_i$max_overlaps
    isize_mat[, j]    <- df_i$mean_isize
    cids[j]           <- results[[i]]$cell_id
    n_reads_v[j]      <- sum(df_i$read_counts, na.rm = TRUE)
    n_ov_v[j]         <- sum(df_i$overlaps, na.rm = TRUE)
    med_isize_v[j]    <- median(df_i$mean_isize, na.rm = TRUE)
  }

  keep <- !is.na(cids)
  if (sum(keep) == 0L) stop("No cells with matching bin coordinates.")

  cids_k <- cids[keep]
  colnames(reads_mat)    <- cids_k
  colnames(overlaps_mat) <- cids_k
  colnames(maxov_mat)    <- cids_k
  colnames(isize_mat)    <- cids_k

  new_splat(
    reads        = reads_mat[, keep, drop = FALSE],
    overlaps     = overlaps_mat[, keep, drop = FALSE],
    max_overlaps = maxov_mat[, keep, drop = FALSE],
    mean_isize   = isize_mat[, keep, drop = FALSE],
    bin_coords   = bin_coords,
    cell_meta    = data.frame(
      cell_id      = cids_k,
      bam_path     = NA_character_,
      n_reads      = n_reads_v[keep],
      n_overlaps   = n_ov_v[keep],
      median_isize = med_isize_v[keep],
      stringsAsFactors = FALSE
    ),
    params = list(
      genome    = genome,
      binsize   = as.integer(binsize),
      mapq      = as.integer(mapq),
      max_isize = as.integer(max_isize),
      tn5_trim  = as.integer(tn5_trim),
      source    = "splat_collect",
      csv_dir   = normalizePath(csv_dir),
      timestamp = Sys.time()
    )
  )
}
