#' Batch-process BAM files into a splat object
#'
#' Processes each BAM file with [process_bam_r()], assembles the per-cell
#' matrices, and returns a [splat] object ready for GC correction and CN
#' calling.
#'
#' Fragment filtering is applied in this order inside the C++ layer:
#' \enumerate{
#'   \item MAPQ filter (\code{mapq}).
#'   \item Insert-size filter (\code{max_isize}) — pre-trim.
#'   \item Tn5 trim (\code{tn5_trim} bp each end).
#'   \item Post-trim length filters (\code{min_fragment_length},
#'         \code{max_fragment_length}).
#'   \item Shadow-fragment filter: fragments sharing a start or end coordinate
#'         with a longer same-strand fragment are removed.
#' }
#'
#' @param bam_file_list        Character vector of BAM file paths.
#' @param genome               Character. Genome build label. Controls
#'                             chromosome naming: \code{"hg38"}/\code{"GRCh38"}
#'                             use \code{chr}-prefixed names (e.g.
#'                             \code{"chr1"}); \code{"hg19"}/\code{"GRCh37"}
#'                             use unprefixed names (e.g. \code{"1"}).
#'                             Default \code{"hg38"}.
#' @param binsize              Integer. Bin size in bp (default 1,000,000).
#' @param mapq                 Integer. Minimum MAPQ (default 30).
#' @param max_isize            Integer. Maximum raw insert size, bp (default 1000).
#' @param tn5_trim             Integer. Bp trimmed from each fragment end
#'                             (default 10).
#' @param min_fragment_length  Integer. Minimum post-trim fragment length, bp
#'                             (default 50).
#' @param max_fragment_length  Integer. Maximum post-trim fragment length, bp
#'                             (default 600). Fragments above this threshold
#'                             are likely chimeric ligation products.
#' @param workers              Integer. Parallel workers via \code{mclapply}
#'                             (default 1).
#'
#' @return A [splat] object. The \code{cell_meta} slot contains:
#'   \describe{
#'     \item{cell_id}{Cell identifier (BAM filename without extension).}
#'     \item{bam_path}{Full path to the BAM file.}
#'     \item{n_reads}{Total shadow-adjusted fragment count across all bins.}
#'     \item{n_overlaps}{Total pairwise overlap count across all bins.}
#'     \item{median_fragment_length}{Median of per-bin E[t] values.}
#'     \item{n_shadows}{Total shadow fragments removed across all bins.}
#'     \item{shadow_frac}{Fraction of all pre-filter fragments removed as
#'           shadows. Values above ~0.10 may indicate library-prep artefacts.}
#'   }
#'   The object also gains a \code{shadow_counts} matrix (bins x cells)
#'   containing per-bin shadow-removal counts.
#'
#' @export
splat_processBam <- function(bam_file_list,
                             genome              = "hg38",
                             binsize             = 1e6L,
                             mapq                = 30L,
                             max_isize           = 1000L,
                             tn5_trim            = 10L,
                             min_fragment_length = 50L,
                             max_fragment_length = 600L,
                             workers             = 1L) {

  # ---- input validation ---------------------------------------------------
  bam_file_list <- as.character(bam_file_list)
  n <- length(bam_file_list)
  if (n == 0L) stop("bam_file_list is empty.")

  missing_bams <- !file.exists(bam_file_list)
  if (any(missing_bams)) {
    warning(sum(missing_bams), " BAM file(s) not found — skipping.",
            call. = FALSE)
    bam_file_list <- bam_file_list[!missing_bams]
    n <- length(bam_file_list)
  }
  if (n == 0L) stop("No valid BAM files remaining.")

  cell_ids <- tools::file_path_sans_ext(basename(bam_file_list))
  if (anyDuplicated(cell_ids))
    stop("Duplicate cell IDs from BAM filenames.")

  binsize             <- as.integer(binsize)
  mapq                <- as.integer(mapq)
  max_isize           <- as.integer(max_isize)
  tn5_trim            <- as.integer(tn5_trim)
  min_fragment_length <- as.integer(min_fragment_length)
  max_fragment_length <- as.integer(max_fragment_length)
  workers             <- min(as.integer(workers), n)

  if (max_fragment_length <= min_fragment_length)
    stop("max_fragment_length must be > min_fragment_length")

  # Build chromosome list once from genome label — passed to every C++ call.
  # .build_chroms() raises an informative error for unknown genome strings.
  chroms <- .build_chroms(genome)

  message(sprintf(
    paste("splat: processing %d cells",
          "(workers=%d, genome=%s, binsize=%d, mapq=%d,",
          "frag=[%d,%d]bp, tn5_trim=%dbp)"),
    n, workers, genome, binsize, mapq,
    min_fragment_length, max_fragment_length, tn5_trim))

  t0 <- proc.time()

  # ---- per-cell processing ------------------------------------------------
  safe_process <- function(i) {
    tryCatch({
      res <- process_bam_file(bam_file_list[i],
                              binsize, mapq, max_isize, tn5_trim,
                              min_fragment_length, max_fragment_length,
                              chroms)
      df  <- bam_to_df(res)

      # Empty result: no chromosomes survived filtering.
      # Most common causes:
      #   - chromosome naming mismatch (chr-prefix vs no prefix)
      #   - all reads filtered out by mapq / fragment-length filters
      #   - stale BAM index causing empty iterators
      if (is.null(df) || nrow(df) == 0L)
        stop("No fragments returned after filtering. ",
             "Check: (1) genome='", genome, "' matches BAM chromosome naming ",
             "(header uses '", genome, "'-style names?); ",
             "(2) fragment-length filters [", min_fragment_length, ",",
             max_fragment_length, "] bp are not too aggressive; ",
             "(3) BAM index is current (samtools index <bam>).")

      list(cell_id = cell_ids[i], status = "ok", df = df,
           error = NA_character_)
    }, error = function(e) {
      list(cell_id = cell_ids[i], status = "failed", df = NULL,
           error = conditionMessage(e))
    })
  }

  if (workers > 1L) {
    results <- parallel::mclapply(seq_len(n), safe_process,
                                  mc.cores        = workers,
                                  mc.preschedule  = TRUE)
  } else {
    results <- lapply(seq_len(n), function(i) {
      if (n > 1L && i %% max(1L, n %/% 20L) == 0L)
        message(sprintf("  [%d / %d]", i, n))
      safe_process(i)
    })
  }

  elapsed <- (proc.time() - t0)["elapsed"]
  message(sprintf("splat: finished in %.1fs", elapsed))

  # ---- collect results ----------------------------------------------------
  statuses <- vapply(results, `[[`, character(1L), "status")
  ok_idx   <- which(statuses == "ok")
  fail_idx <- which(statuses == "failed")

  for (fi in fail_idx)
    warning(sprintf("Cell '%s' failed: %s",
                    results[[fi]]$cell_id, results[[fi]]$error),
            call. = FALSE)
  if (length(ok_idx) == 0L) stop("All cells failed.")

  message(sprintf("splat: %d cells passed, %d failed",
                  length(ok_idx), length(fail_idx)))

  # ---- assemble matrices --------------------------------------------------
  ref_df <- results[[ok_idx[1L]]]$df
  bin_coords <- data.frame(
    chrom  = ref_df$chrom,
    start  = ref_df$start,
    end    = ref_df$end,
    chrlen = ref_df$chrlen,
    stringsAsFactors = FALSE
  )
  nbins     <- nrow(bin_coords)
  ncells_ok <- length(ok_idx)

  reads_mat    <- matrix(NA_real_, nbins, ncells_ok)
  overlaps_mat <- matrix(NA_real_, nbins, ncells_ok)
  maxov_mat    <- matrix(NA_real_, nbins, ncells_ok)
  mfl_mat      <- matrix(NA_real_, nbins, ncells_ok)
  teff_mat     <- matrix(NA_real_, nbins, ncells_ok)
  shadow_mat   <- matrix(NA_real_, nbins, ncells_ok)

  ok_cids    <- character(ncells_ok)
  ok_bams    <- character(ncells_ok)
  ok_nrd     <- numeric(ncells_ok)
  ok_nov     <- numeric(ncells_ok)
  ok_mfl     <- numeric(ncells_ok)
  ok_nshadow <- numeric(ncells_ok)

  col <- 0L
  for (i in ok_idx) {
    col  <- col + 1L
    df_i <- results[[i]]$df

    # Defensive guard: should not happen after safe_process fix, but
    # protects against any future code path that could produce a NULL df.
    if (is.null(df_i)) {
      warning(sprintf("Cell '%s' has NULL df — dropping.",
                      results[[i]]$cell_id), call. = FALSE)
      ok_cids[col] <- NA_character_
      next
    }

    if (nrow(df_i) != nbins) {
      warning(sprintf(
        "Cell '%s' has %d bins but reference has %d — dropping. ",
        results[[i]]$cell_id, nrow(df_i), nbins,
        "This may indicate mixed genome builds in the BAM file list."),
        call. = FALSE)
      ok_cids[col] <- NA_character_
      next
    }

    reads_mat[, col]    <- df_i$read_counts
    overlaps_mat[, col] <- df_i$overlaps
    maxov_mat[, col]    <- df_i$max_overlaps
    mfl_mat[, col]      <- df_i$mean_fragment_length
    teff_mat[, col]     <- df_i$t_eff
    shadow_mat[, col]   <- df_i$shadow_counts

    ok_cids[col]    <- results[[i]]$cell_id
    ok_bams[col]    <- bam_file_list[i]
    ok_nrd[col]     <- sum(df_i$read_counts,         na.rm = TRUE)
    ok_nov[col]     <- sum(df_i$overlaps,             na.rm = TRUE)
    ok_mfl[col]     <- median(df_i$mean_fragment_length, na.rm = TRUE)
    ok_nshadow[col] <- sum(df_i$shadow_counts,        na.rm = TRUE)
  }

  keep <- !is.na(ok_cids)
  if (sum(keep) == 0L) stop("No cells with matching bin coordinates.")

  cids <- ok_cids[keep]
  colnames(reads_mat)    <- cids
  colnames(overlaps_mat) <- cids
  colnames(maxov_mat)    <- cids
  colnames(mfl_mat)      <- cids
  colnames(teff_mat)     <- cids
  colnames(shadow_mat)   <- cids

  # shadow_frac = shadows / (reads + shadows)
  # (reads is already shadow-adjusted, so total raw = reads + shadows)
  ok_shadow_frac <- ifelse(
    (ok_nrd[keep] + ok_nshadow[keep]) > 0,
    ok_nshadow[keep] / (ok_nrd[keep] + ok_nshadow[keep]),
    NA_real_
  )

  new_splat(
    reads                = reads_mat[, keep, drop = FALSE],
    overlaps             = overlaps_mat[, keep, drop = FALSE],
    max_overlaps         = maxov_mat[, keep, drop = FALSE],
    mean_fragment_length = mfl_mat[, keep, drop = FALSE],
    t_eff                = teff_mat[, keep, drop = FALSE],
    shadow_counts        = shadow_mat[, keep, drop = FALSE],
    bin_coords           = bin_coords,
    cell_meta = data.frame(
      cell_id                = cids,
      bam_path               = ok_bams[keep],
      n_reads                = ok_nrd[keep],
      n_overlaps             = ok_nov[keep],
      median_fragment_length = ok_mfl[keep],
      n_shadows              = ok_nshadow[keep],
      shadow_frac            = ok_shadow_frac,
      stringsAsFactors       = FALSE
    ),
    params = list(
      genome              = genome,
      binsize             = binsize,
      mapq                = mapq,
      max_isize           = max_isize,
      tn5_trim            = tn5_trim,
      min_fragment_length = min_fragment_length,
      max_fragment_length = max_fragment_length,
      workers             = workers,
      n_input             = n,
      n_failed            = length(fail_idx),
      timestamp           = Sys.time()
    )
  )
}
