`%||%` <- function(a, b) if (is.null(a)) b else a

#' Create a splat object
#'
#' @param reads                Bins × cells integer matrix of read counts.
#' @param overlaps             Bins × cells integer matrix of overlap counts.
#' @param max_overlaps         Bins × cells integer matrix of max depth.
#' @param mean_fragment_length Bins × cells numeric matrix, E[t] per bin.
#' @param t_eff                Bins × cells numeric matrix, E[t²]/E[t] per bin.
#' @param shadow_counts        Bins × cells integer matrix of shadow fragments
#'                             removed per bin. \code{NULL} for objects created
#'                             before shadow filtering was added (backward
#'                             compatible).
#' @param bin_coords           Data frame with columns chrom, start, end, chrlen.
#' @param cell_meta            Data frame with one row per cell.
#' @param params               Named list of processing parameters.
#'
#' @return A validated \code{splat} object.
#' @export
new_splat <- function(reads, overlaps, max_overlaps,
                      mean_fragment_length, t_eff,
                      shadow_counts = NULL,          # optional — NULL for legacy objects
                      bin_coords, cell_meta, params) {
  obj <- structure(
    list(
      reads                = reads,
      overlaps             = overlaps,
      max_overlaps         = max_overlaps,
      mean_fragment_length = mean_fragment_length,
      t_eff                = t_eff,
      shadow_counts        = shadow_counts,          # NULL if not supplied
      bin_coords           = bin_coords,
      cell_meta            = cell_meta,
      params               = params
    ),
    class = "splat"
  )
  validate_splat(obj)
  obj
}

validate_splat <- function(x) {
  # Required slots — shadow_counts is optional (NULL = legacy object)
  required <- c("reads", "overlaps", "max_overlaps",
                "mean_fragment_length", "t_eff",
                "bin_coords", "cell_meta", "params")
  missing_slots <- setdiff(required, names(x))
  if (length(missing_slots) > 0L)
    stop("splat object missing: ", paste(missing_slots, collapse = ", "))

  nb <- nrow(x$reads)
  nc <- ncol(x$reads)

  # Dimension check on core matrices
  for (m in c("reads", "overlaps", "max_overlaps",
              "mean_fragment_length", "t_eff")) {
    if (!is.matrix(x[[m]]))
      stop("`", m, "` must be a matrix.")
    if (nrow(x[[m]]) != nb || ncol(x[[m]]) != nc)
      stop("`", m, "` dimensions don't match `reads` (", nb, " x ", nc, ").")
  }

  # shadow_counts is optional: validate only when present
  if (!is.null(x$shadow_counts)) {
    if (!is.matrix(x$shadow_counts))
      stop("`shadow_counts` must be a matrix.")
    if (nrow(x$shadow_counts) != nb || ncol(x$shadow_counts) != nc)
      stop("`shadow_counts` dimensions don't match `reads` (", nb, " x ", nc, ").")
  }

  if (nrow(x$bin_coords) != nb)
    stop("`bin_coords` rows (", nrow(x$bin_coords), ") != bins (", nb, ").")
  if (nrow(x$cell_meta) != nc)
    stop("`cell_meta` rows (", nrow(x$cell_meta), ") != cells (", nc, ").")
  if (!"cell_id" %in% names(x$cell_meta))
    stop("`cell_meta` must contain a `cell_id` column.")

  invisible(TRUE)
}

#' @export
is_splat <- function(x) inherits(x, "splat")

#' @export
print.splat <- function(x, ...) {
  cat(sprintf("splat object: %d cells x %s bins (%s kb)\n",
              ncol(x$reads),
              format(nrow(x$reads), big.mark = ","),
              x$params$binsize / 1000))
  cat(sprintf("  genome : %s\n", x$params$genome %||% "not set"))
  # Shadow filtering QC
  if (!is.null(x$shadow_counts) &&
      "shadow_frac" %in% names(x$cell_meta)) {
    sf <- x$cell_meta$shadow_frac
    cat(sprintf("  shadow filter: yes (median %.1f%% removed per cell)\n",
                median(sf, na.rm = TRUE) * 100))
  }
  if (!is.null(x$reads_corrected)) {
    n_use <- sum(x$bin_coords$use_bin, na.rm = TRUE)
    cat(sprintf("  bias corrected: yes (%d usable bins)\n", n_use))
  }
  if (!is.null(x$reads_vst))
    cat("  variance stabilized: yes\n")
  if (!is.null(x$segment_id)) {
    n_seg_cells <- sum(!vapply(x$segments, is.null, logical(1L)))
    cat(sprintf("  segmented: yes (%d cells)\n", n_seg_cells))
  }
  if (!is.null(x$copy_number)) {
    n_cn_cells <- sum(!vapply(x$cn_calls, is.null, logical(1L)))
    sccno_p    <- x$params$sccno
    model_str  <- if (!is.null(sccno_p))
      paste0(sccno_p$model, if (!sccno_p$use_kappa) ", kappa=0" else "")
    else ""
    cat(sprintf("  CN called: yes (%d cells%s)\n",
                n_cn_cells,
                if (nchar(model_str) > 0) paste0(" | ", model_str) else ""))
  }
  invisible(x)
}

#' @export
summary.splat <- function(object, ...) {
  x  <- object
  nb <- nrow(x$reads)
  nc <- ncol(x$reads)

  cat("=== splat summary ===\n")
  cat(sprintf("Cells        : %d\n", nc))
  cat(sprintf("Bins         : %s  (%s kb)\n",
              format(nb, big.mark = ","), x$params$binsize / 1000))
  cat(sprintf("Genome       : %s\n", x$params$genome %||% "not set"))

  if (nc > 0L) {
    rd <- colSums(x$reads, na.rm = TRUE)
    ov <- colSums(x$overlaps, na.rm = TRUE)
    cat(sprintf("Reads/cell   : median %s  [%s - %s]\n",
                format(median(rd), big.mark = ","),
                format(min(rd),    big.mark = ","),
                format(max(rd),    big.mark = ",")))
    cat(sprintf("Overlaps/cell: median %s  [%s - %s]\n",
                format(median(ov), big.mark = ","),
                format(min(ov),    big.mark = ","),
                format(max(ov),    big.mark = ",")))

    # Fragment length
    if ("median_fragment_length" %in% names(x$cell_meta)) {
      mfl <- x$cell_meta$median_fragment_length
      cat(sprintf("Fragment len : median %.0f bp  [%.0f - %.0f]\n",
                  median(mfl, na.rm = TRUE),
                  min(mfl,    na.rm = TRUE),
                  max(mfl,    na.rm = TRUE)))
    }

    # Shadow filter QC — only if shadow_counts slot is populated
    if (!is.null(x$shadow_counts) &&
        all(c("n_shadows", "shadow_frac") %in% names(x$cell_meta))) {
      sf  <- x$cell_meta$shadow_frac
      nsh <- x$cell_meta$n_shadows
      cat(sprintf("Shadow filter: median %.1f%%  [%.1f%% - %.1f%%]  (total removed: %s)\n",
                  median(sf,  na.rm = TRUE) * 100,
                  min(sf,     na.rm = TRUE) * 100,
                  max(sf,     na.rm = TRUE) * 100,
                  format(sum(nsh, na.rm = TRUE), big.mark = ",")))
      # Flag cells with high shadow fraction
      high_shadow <- x$cell_meta$cell_id[!is.na(sf) & sf > 0.10]
      if (length(high_shadow) > 0L)
        cat(sprintf("  WARNING: %d cell(s) with shadow_frac > 10%%: %s\n",
                    length(high_shadow),
                    paste(high_shadow, collapse = ", ")))
    }
  }

  if (!is.null(x$reads_corrected)) {
    bc    <- x$params$bias_correction
    n_use <- sum(x$bin_coords$use_bin, na.rm = TRUE)
    cat(sprintf("Bias corrected: yes (span=%.2f, %d usable bins)\n",
                bc$span %||% NA, n_use))
    if (!is.null(x$overlaps_corrected))
      cat("  overlaps corrected: yes\n")
  } else {
    cat("Bias corrected: no\n")
  }

  if (!is.null(x$reads_vst))
    cat("Variance stabilized: yes (Freeman-Tukey)\n")

  invisible(x)
}

#' Subset a splat object
#'
#' @param x A \code{splat} object.
#' @param i Bin indices (integer or logical).
#' @param j Cell indices (integer, logical, or character cell IDs).
#'
#' @return A subsetted \code{splat} object with all populated slots carried over.
#' @export
`[.splat` <- function(x, i, j, ...) {
  if (missing(i)) i <- seq_len(nrow(x$reads))
  if (missing(j)) j <- seq_len(ncol(x$reads))
  if (is.character(j)) {
    j <- match(j, x$cell_meta$cell_id)
    if (any(is.na(j))) stop("Unknown cell_id(s) in subset.")
  }

  out <- new_splat(
    reads                = x$reads[i, j, drop = FALSE],
    overlaps             = x$overlaps[i, j, drop = FALSE],
    max_overlaps         = x$max_overlaps[i, j, drop = FALSE],
    mean_fragment_length = x$mean_fragment_length[i, j, drop = FALSE],
    t_eff                = x$t_eff[i, j, drop = FALSE],
    shadow_counts        = if (!is.null(x$shadow_counts))    # carry over if present
                             x$shadow_counts[i, j, drop = FALSE]
                           else NULL,
    bin_coords           = x$bin_coords[i, , drop = FALSE],
    cell_meta            = x$cell_meta[j, , drop = FALSE],
    params               = x$params
  )

  # Carry over corrected matrices if present
  if (!is.null(x$reads_corrected))
    out$reads_corrected <- x$reads_corrected[i, j, drop = FALSE]
  if (!is.null(x$overlaps_corrected))
    out$overlaps_corrected <- x$overlaps_corrected[i, j, drop = FALSE]

  # Carry over VST matrices if present
  if (!is.null(x$reads_vst))
    out$reads_vst <- x$reads_vst[i, j, drop = FALSE]
  if (!is.null(x$overlaps_vst))
    out$overlaps_vst <- x$overlaps_vst[i, j, drop = FALSE]

  # Carry over segmentation results if present
  if (!is.null(x$segment_id))
    out$segment_id <- x$segment_id[i, j, drop = FALSE]
  if (!is.null(x$segments)) {
    kept_cells   <- x$cell_meta$cell_id[j]
    out$segments <- x$segments[intersect(names(x$segments), kept_cells)]
  }

  # Carry over copy number results if present
  if (!is.null(x$copy_number))
    out$copy_number <- x$copy_number[i, j, drop = FALSE]
  if (!is.null(x$cn_calls)) {
    kept_cells   <- x$cell_meta$cell_id[j]
    out$cn_calls <- x$cn_calls[intersect(names(x$cn_calls), kept_cells)]
  }

  out
}

#' @export
ncells <- function(x) UseMethod("ncells")
#' @export
ncells.splat <- function(x) ncol(x$reads)

#' @export
nbins <- function(x) UseMethod("nbins")
#' @export
nbins.splat <- function(x) nrow(x$reads)

#' @export
cell_ids <- function(x) UseMethod("cell_ids")
#' @export
cell_ids.splat <- function(x) x$cell_meta$cell_id
