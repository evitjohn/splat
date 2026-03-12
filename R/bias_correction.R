################################################################################
# R/bias_correction.R
#
# splat_BiasCorrection()  -- Annotate bins with GC/mappability/blacklist,
#                            then apply per-cell LOESS GC correction to
#                            reads and overlaps matrices.
################################################################################

#' GC and mappability bias correction for a splat object
#'
#' Annotates bins with GC content, mappability, and blacklist status, then
#' applies per-cell LOESS GC bias correction (Benjamini & Speed 2012) to
#' the `reads` and `overlaps` matrices.
#'
#' @param x A [splat] object from [splat_processBam()] or [splat_collect()].
#' @param genome Character. Genome build: `"hg38"` or `"hg19"`.
#'   If `NULL` (default), uses `x$params$genome`.
#' @param mappability_cutoff Numeric (0-1). Bins with mean mappability below
#'   this are excluded. Default `0.9`.
#' @param blacklist Logical. Exclude ENCODE blacklist bins? Default `TRUE`.
#' @param high_n_cutoff Numeric (0-1). Bins with N-fraction above this are
#'   excluded. Default `0.1`.
#' @param span Numeric. LOESS smoothing span for GC correction. Default `0.3`.
#' @param min_bins Integer. Minimum usable bins per cell to fit LOESS.
#'   Cells with fewer usable bins get NA corrections. Default `100L`.
#' @param correct_overlaps Logical. Also correct the `overlaps` matrix?
#'   Default `TRUE`.
#' @param workers Integer. Number of parallel workers for per-cell correction.
#'   Default `1L` (sequential).
#'
#' @return A modified [splat] object with:
#'   - `bin_coords` augmented with `gc_content`, `n_content`, `mappability`,
#'     `is_blacklist`, `use_bin`, `abspos`, `arm`
#'   - `reads_corrected` matrix (bins x cells) — GC-corrected read counts
#'   - `overlaps_corrected` matrix (bins x cells) — GC-corrected overlaps
#'     (if `correct_overlaps = TRUE`)
#'
#' @details
#' **Reference loading.** For standard bin sizes (100 kb, 250 kb, 500 kb,
#' 1 Mb) on hg38 or hg19, a pre-computed reference is loaded from
#' `inst/extdata/`. For custom bin sizes, GC content is computed on the fly
#' from BSgenome (mappability and blacklist are not available in fallback).
#'
#' **Per-cell LOESS correction.** For each cell, a LOESS curve is fit on
#' usable bins (`use_bin = TRUE`, counts > 0) predicting read depth from
#' GC content. Counts are divided by the LOESS prediction and rescaled so
#' the median usable bin equals 1.
#'
#' **Depth normalisation.** The corrected matrices are on a ratio scale
#' (median = 1 per cell), which effectively normalises for sequencing depth.
#' No separate depth normalisation step is needed.
#'
#' @examples
#' \dontrun{
#' sp <- splat_processBam(bams, genome = "hg38", workers = 8)
#' sp <- splat_BiasCorrection(sp)
#'
#' # Check: corrected matrices are now present
#' dim(sp$reads_corrected)
#'
#' # Usable bins
#' table(sp$bin_coords$use_bin)
#' }
#'
#' @references
#' Benjamini Y and Speed TP (2012) Summarizing and correcting the GC content
#' bias in high-throughput sequencing. *Nucleic Acids Research* 40(10): e72.
#'
#' @export
splat_BiasCorrection <- function(x,
                                  genome             = NULL,
                                  mappability_cutoff = 0.9,
                                  blacklist          = TRUE,
                                  high_n_cutoff      = 0.1,
                                  span               = 0.3,
                                  min_bins           = 100L,
                                  correct_overlaps   = TRUE,
                                  workers            = 1L) {

  stopifnot(inherits(x, "splat"))

  # ---- resolve genome -------------------------------------------------------
  if (is.null(genome)) {
    genome <- x$params$genome
  }
  if (is.null(genome) || !genome %in% c("hg38", "hg19")) {
    stop("genome must be 'hg38' or 'hg19'. ",
         "Set it in splat_processBam(genome=...) or pass it here.")
  }

  binsize <- x$params$binsize
  nc      <- ncol(x$reads)

  message(sprintf("splat_BiasCorrection: %d cells, genome=%s, binsize=%d",
                  nc, genome, binsize))

  # ---- Step 1: annotate bin_coords ------------------------------------------
  message("Step 1: Loading GC/mappability reference...")

  ref <- .load_reference(genome, binsize)

  if (!is.null(ref)) {
    x$bin_coords <- .annotate_from_reference(
      x$bin_coords, ref,
      mappability_cutoff, blacklist, high_n_cutoff
    )
  } else {
    x$bin_coords <- .annotate_from_bsgenome(
      x$bin_coords, genome, high_n_cutoff
    )
  }

  use_bin <- x$bin_coords$use_bin
  gc      <- x$bin_coords$gc_content
  n_use   <- sum(use_bin, na.rm = TRUE)
  n_excl  <- sum(!use_bin, na.rm = TRUE)
  message(sprintf("  %d usable bins, %d excluded (%.1f%%)",
                  n_use, n_excl, 100 * n_excl / length(use_bin)))

  # ---- Step 2: per-cell LOESS GC correction ---------------------------------
  message("Step 2: GC correction (LOESS, span=", span, ")...")

  correct_matrix <- function(mat, label) {
    corrected <- matrix(NA_real_, nrow = nrow(mat), ncol = ncol(mat))
    colnames(corrected) <- colnames(mat)

    t0 <- proc.time()

    if (workers > 1L) {
      cols <- parallel::mclapply(seq_len(ncol(mat)), function(j) {
        .correct_gc_vector(mat[, j], gc, use_bin, span, min_bins)
      }, mc.cores = min(as.integer(workers), ncol(mat)))
      for (j in seq_len(ncol(mat))) {
        corrected[, j] <- cols[[j]]
      }
    } else {
      for (j in seq_len(ncol(mat))) {
        corrected[, j] <- .correct_gc_vector(
          mat[, j], gc, use_bin, span, min_bins
        )
        if (nc > 10 && j %% max(1L, nc %/% 10L) == 0L) {
          message(sprintf("  %s: [%d / %d]", label, j, nc))
        }
      }
    }

    elapsed <- (proc.time() - t0)["elapsed"]
    n_ok <- sum(!is.na(corrected[1, ]))
    message(sprintf("  %s: %d/%d cells corrected in %.1fs",
                    label, n_ok, nc, elapsed))
    corrected
  }

  x$reads_corrected <- correct_matrix(x$reads, "reads")

  if (correct_overlaps) {
    x$overlaps_corrected <- correct_matrix(x$overlaps, "overlaps")
  }

  # ---- store correction params in params ------------------------------------
  x$params$bias_correction <- list(
    genome             = genome,
    mappability_cutoff = mappability_cutoff,
    blacklist          = blacklist,
    high_n_cutoff      = high_n_cutoff,
    span               = span,
    min_bins           = min_bins,
    correct_overlaps   = correct_overlaps,
    n_usable_bins      = n_use,
    timestamp          = Sys.time()
  )

  message("splat_BiasCorrection: done.")
  x
}
