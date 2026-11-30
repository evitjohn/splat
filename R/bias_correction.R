################################################################################
# R/bias_correction.R
#
# splat_BiasCorrection()  -- Annotate bins with GC/mappability/blacklist and
#                            the SPLAT mask (chrY, hotspot, PAR), then apply
#                            per-cell LOESS GC correction to reads and overlaps.
#
# The bin mask used by splat_calibrate() and runSplat() is built HERE, once,
# and stored in bin_coords (is_hotspot, is_par, splat_mask). Downstream steps
# only read it. (.splat_mask_bins() is also called by splat_calibrate() for
# objects produced before this column existed.)
################################################################################

# Fixed hg38 hotspot bins: autosomal 1 Mb bins that pass the mappability and
# blacklist filters yet carry an overlap ratio far above any copy-number state
# (paralogous sequence absent from the reference, mapping uniquely to the one
# copy present). Matched by coordinate overlap, so they apply at other bin sizes.
# splat_crossK() gives the data-driven equivalent (k_cross) for any genome.
HOTSPOT_HG38 <- data.frame(
  chrom = c("chr18","chr3","chr17","chr17","chr10","chr10","chr10","chr12","chr7",
            "chr1","chr1","chr2","chr13","chr5","chr8","chr19","chr19"),
  start = c(1, 75000001, 21000001, 83000001, 133000001, 38000001, 42000001,
            133000001, 159000001, 2000001, 16000001, 109000001, 114000001,
            69000001, 85000001, 27000001, 58000001),
  width = 1e6)
PAR_HG38 <- data.frame(start = c(10001, 155701383), end = c(2781479, 156030895))
PAR_HG19 <- data.frame(start = c(60001, 154931044), end = c(2699520, 155260560))

#' Add the SPLAT bin mask to bin_coords
#'
#' splat_mask = use_bin & !chrY & !hotspot & !PAR. Requires `use_bin` (from the
#' mappability / blacklist / N-content annotation).
#'
#' @param bc bin_coords data.frame with chrom, start, end, use_bin.
#' @param genome "hg38" or "hg19".
#' @param hotspots "hg38" (fixed list, applied only when genome == "hg38"), "data" (bins whose cross-cell overlap
#'   ratio `k_cross` from [splat_crossK()] exceeds `kcross_cutoff`), "both", or "none".
#' @param kcross_cutoff k_cross above which a bin is a hotspot for hotspots = "data" / "both". Default 1.5
#'   (independent cells give k_cross ~ 1.0-1.05; paralogous bins give 3-50).
#' @param par mask the chrX pseudo-autosomal regions.
#' @return bc with columns is_hotspot, is_par, splat_mask.
#' @keywords internal
#' @noRd
.splat_mask_bins <- function(bc, genome = "hg38", hotspots = c("hg38", "data", "both", "none"), kcross_cutoff = 1.5, par = TRUE) {
  hotspots <- match.arg(hotspots)
  if (is.null(bc$use_bin)) stop("bin_coords has no use_bin column; run splat_BiasCorrection() first.")
  chrom <- .chrom_norm(bc$chrom)
  m <- as.logical(bc$use_bin); m[is.na(m)] <- FALSE
  m <- m & chrom != "chrY"
  hot <- rep(FALSE, nrow(bc)); pr <- rep(FALSE, nrow(bc))
  if (hotspots %in% c("hg38", "both") && genome == "hg38")
    for (i in seq_len(nrow(HOTSPOT_HG38)))
      hot <- hot | (chrom == HOTSPOT_HG38$chrom[i] & bc$end >= HOTSPOT_HG38$start[i] &
                    bc$start <= HOTSPOT_HG38$start[i] + HOTSPOT_HG38$width[i] - 1)
  if (hotspots %in% c("data", "both")) {
    if (is.null(bc$k_cross)) stop("hotspots = \"data\" needs bin_coords$k_cross: run splat_crossK() before splat_BiasCorrection().")
    kc <- bc$k_cross; hot <- hot | (is.finite(kc) & kc > kcross_cutoff)
  }
  if (par) { P <- if (genome == "hg19") PAR_HG19 else PAR_HG38
    for (i in seq_len(nrow(P))) pr <- pr | (chrom == "chrX" & bc$end >= P$start[i] & bc$start <= P$end[i]) }
  bc$is_hotspot <- hot; bc$is_par <- pr; bc$splat_mask <- m & !hot & !pr
  bc
}

# Internal helpers of the installed `splat` package (.load_reference, .annotate_from_reference,
# .annotate_from_bsgenome, .correct_gc_vector). When this file is sourced on top of the installed
# package instead of being built into it, they are taken from the package namespace.
.splat_internal <- function(name) {
  if (exists(name, mode = "function")) get(name, mode = "function") else utils::getFromNamespace(name, "splat")
}

#' GC and mappability bias correction for a splat object
#'
#' Annotates bins with GC content, mappability, blacklist status and the SPLAT
#' mask, then applies per-cell LOESS GC bias correction (Benjamini & Speed 2012)
#' to the `reads` and `overlaps` matrices.
#'
#' @param x A \code{splat} object from [splat_processBam()].
#' @param genome "hg38" or "hg19". `NULL` (default): `x$params$genome`.
#' @param mappability_cutoff bins with mean mappability below this are excluded. Default 0.9.
#' @param blacklist exclude ENCODE blacklist bins. Default TRUE.
#' @param high_n_cutoff bins with N-fraction above this are excluded. Default 0.1.
#' @param hotspots "hg38" (fixed hotspot list, hg38 only), "data" (bins with `k_cross` > `kcross_cutoff`, from
#'   [splat_crossK()]; the only option with teeth for hg19), "both", or "none".
#' @param kcross_cutoff hotspot threshold on k_cross for hotspots = "data" / "both". Default 1.5.
#' @param span LOESS span for GC correction. Default 0.3.
#' @param min_bins minimum usable bins per cell to fit LOESS. Default 100.
#' @param correct_overlaps also correct the `overlaps` matrix. Default TRUE.
#' @param workers parallel workers. Default 1.
#'
#' @return The object with `bin_coords` augmented (`gc_content`, `n_content`,
#'   `mappability`, `is_blacklist`, `use_bin`, `abspos`, `arm`, `is_hotspot`,
#'   `is_par`, `splat_mask`) and `reads_corrected` / `overlaps_corrected`
#'   matrices (ratio scale, median usable bin = 1 per cell).
#' @references Benjamini Y and Speed TP (2012) NAR 40(10): e72.
#' @export
splat_BiasCorrection <- function(x,
                                  genome             = NULL,
                                  mappability_cutoff = 0.9,
                                  blacklist          = TRUE,
                                  high_n_cutoff      = 0.1,
                                  hotspots           = c("hg38", "data", "both", "none"),
                                  kcross_cutoff      = 1.5,
                                  span               = 0.3,
                                  min_bins           = 100L,
                                  correct_overlaps   = TRUE,
                                  workers            = 1L) {

  stopifnot(inherits(x, "splat"))
  hotspots <- match.arg(hotspots)

  if (is.null(genome)) genome <- x$params$genome
  if (is.null(genome) || !genome %in% c("hg38", "hg19"))
    stop("genome must be 'hg38' or 'hg19'. Set it in splat_processBam(genome=...) or pass it here.")

  binsize <- x$params$binsize
  nc      <- ncol(x$reads)
  message(sprintf("splat_BiasCorrection: %d cells, genome=%s, binsize=%d", nc, genome, binsize))

  # ---- Step 1: annotate bin_coords (GC, mappability, blacklist, use_bin) ----
  message("Step 1: Loading GC/mappability reference...")
  ref <- .splat_internal(".load_reference")(genome, binsize)
  if (!is.null(ref)) {
    x$bin_coords <- .splat_internal(".annotate_from_reference")(x$bin_coords, ref, mappability_cutoff, blacklist, high_n_cutoff)
  } else {
    x$bin_coords <- .splat_internal(".annotate_from_bsgenome")(x$bin_coords, genome, high_n_cutoff)
  }
  use_bin <- x$bin_coords$use_bin
  gc      <- x$bin_coords$gc_content
  n_use   <- sum(use_bin, na.rm = TRUE)
  n_excl  <- sum(!use_bin, na.rm = TRUE)
  message(sprintf("  %d usable bins, %d excluded (%.1f%%)", n_use, n_excl, 100 * n_excl / length(use_bin)))

  # ---- Step 1b: SPLAT mask (chrY, hotspots, PAR) on top of use_bin ----------
  x$bin_coords <- .splat_mask_bins(x$bin_coords, genome = genome, hotspots = hotspots, kcross_cutoff = kcross_cutoff)
  message(sprintf("  splat_mask: %d bins (%d hotspot, %d PAR, chrY excluded)",
                  sum(x$bin_coords$splat_mask), sum(x$bin_coords$is_hotspot), sum(x$bin_coords$is_par)))

  # ---- Step 2: per-cell LOESS GC correction ---------------------------------
  message("Step 2: GC correction (LOESS, span=", span, ")...")
  .correct_gc_vector <- .splat_internal(".correct_gc_vector")
  correct_matrix <- function(mat, label) {
    corrected <- matrix(NA_real_, nrow = nrow(mat), ncol = ncol(mat)); colnames(corrected) <- colnames(mat)
    t0 <- proc.time()
    if (workers > 1L) {
      cols <- parallel::mclapply(seq_len(ncol(mat)), function(j) .correct_gc_vector(mat[, j], gc, use_bin, span, min_bins),
                                 mc.cores = min(as.integer(workers), ncol(mat)))
      for (j in seq_len(ncol(mat))) corrected[, j] <- cols[[j]]
    } else {
      for (j in seq_len(ncol(mat))) {
        corrected[, j] <- .correct_gc_vector(mat[, j], gc, use_bin, span, min_bins)
        if (nc > 10 && j %% max(1L, nc %/% 10L) == 0L) message(sprintf("  %s: [%d / %d]", label, j, nc))
      }
    }
    message(sprintf("  %s: %d/%d cells corrected in %.1fs", label, sum(!is.na(corrected[1, ])), nc, (proc.time() - t0)["elapsed"]))
    corrected
  }
  x$reads_corrected <- correct_matrix(x$reads, "reads")
  if (correct_overlaps) x$overlaps_corrected <- correct_matrix(x$overlaps, "overlaps")

  x$params$bias_correction <- list(
    genome = genome, mappability_cutoff = mappability_cutoff, blacklist = blacklist,
    high_n_cutoff = high_n_cutoff, hotspots = hotspots, kcross_cutoff = kcross_cutoff, span = span, min_bins = min_bins,
    correct_overlaps = correct_overlaps, n_usable_bins = n_use, n_mask_bins = sum(x$bin_coords$splat_mask),
    timestamp = Sys.time())
  message("splat_BiasCorrection: done.")
  x
}
