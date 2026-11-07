`%||%` <- function(a, b) if (is.null(a)) b else a

#' Create a splat object
#' @param reads,overlaps,max_overlaps,mean_fragment_length,t_eff bins x cells matrices.
#' @param shadow_counts bins x cells matrix of shadow fragments removed (optional).
#' @param bin_coords data.frame with chrom, start, end, chrlen.
#' @param cell_meta data.frame with one row per cell and a cell_id column.
#' @param params named list of processing parameters.
#' @export
new_splat <- function(reads, overlaps, max_overlaps,
                      mean_fragment_length, t_eff,
                      shadow_counts = NULL,
                      bin_coords, cell_meta, params) {
  obj <- structure(
    list(
      reads                = reads,
      overlaps             = overlaps,
      max_overlaps         = max_overlaps,
      mean_fragment_length = mean_fragment_length,
      t_eff                = t_eff,
      shadow_counts        = shadow_counts,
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
  required <- c("reads", "overlaps", "max_overlaps",
                "mean_fragment_length", "t_eff",
                "bin_coords", "cell_meta", "params")
  missing_slots <- setdiff(required, names(x))
  if (length(missing_slots) > 0L)
    stop("splat object missing: ", paste(missing_slots, collapse = ", "))
  nb <- nrow(x$reads); nc <- ncol(x$reads)
  for (m in c("reads", "overlaps", "max_overlaps", "mean_fragment_length", "t_eff")) {
    if (!is.matrix(x[[m]])) stop("`", m, "` must be a matrix.")
    if (nrow(x[[m]]) != nb || ncol(x[[m]]) != nc)
      stop("`", m, "` dimensions don't match `reads` (", nb, " x ", nc, ").")
  }
  if (!is.null(x$shadow_counts)) {
    if (!is.matrix(x$shadow_counts)) stop("`shadow_counts` must be a matrix.")
    if (nrow(x$shadow_counts) != nb || ncol(x$shadow_counts) != nc)
      stop("`shadow_counts` dimensions don't match `reads` (", nb, " x ", nc, ").")
  }
  if (nrow(x$bin_coords) != nb) stop("`bin_coords` rows (", nrow(x$bin_coords), ") != bins (", nb, ").")
  if (nrow(x$cell_meta) != nc) stop("`cell_meta` rows (", nrow(x$cell_meta), ") != cells (", nc, ").")
  if (!"cell_id" %in% names(x$cell_meta)) stop("`cell_meta` must contain a `cell_id` column.")
  invisible(TRUE)
}

#' Is this a splat object?
#' @param x any object.
#' @export
is_splat <- function(x) inherits(x, "splat")

#' @export
print.splat <- function(x, ...) {
  cat(sprintf("splat object: %d cells x %s bins (%s kb)\n", ncol(x$reads),
              format(nrow(x$reads), big.mark = ","), x$params$binsize / 1000))
  cat(sprintf("  genome : %s\n", x$params$genome %||% "not set"))
  if (!is.null(x$params$library_id)) cat(sprintf("  library: %s\n", x$params$library_id))
  if (!is.null(x$shadow_counts) && "shadow_frac" %in% names(x$cell_meta))
    cat(sprintf("  shadow filter: yes (median %.1f%% removed per cell)\n", median(x$cell_meta$shadow_frac, na.rm = TRUE) * 100))
  if (!is.null(x$reads_corrected))
    cat(sprintf("  bias corrected: yes (%d usable bins)\n", sum(x$bin_coords$use_bin, na.rm = TRUE)))
  if (!is.null(x$bin_coords$splat_mask))
    cat(sprintf("  splat mask: %d bins (%d hotspot, %d PAR excluded)\n", sum(x$bin_coords$splat_mask),
                sum(x$bin_coords$is_hotspot %||% FALSE), sum(x$bin_coords$is_par %||% FALSE)))
  if (!is.null(x$reads_vst))
    cat(sprintf("  variance stabilized: yes (%s)\n", x$params$variance_stabilize$transform %||% "Freeman-Tukey"))
  if (!is.null(x$segment_id))
    cat(sprintf("  segmented: yes (%s; %d cells, %d whole-chromosome fallback)\n",
                x$params$segmentation$method %||% "cbs", ncol(x$segment_id),
                sum(x$cell_meta$segmentation_fallback %||% FALSE)))
  if (!is.null(x$params$calibration))
    cat(sprintf("  calibrated: yes (anchor=%s, alpha=%.4f, B=%.3f, beta1=%.5f)\n",
                x$params$calibration$anchor %||% "chrX", x$params$calibration$alpha, x$params$calibration$B, x$params$calibration$beta1))
  if (!is.null(x$copy_number))
    cat(sprintf("  CN called: yes (%d cells, alpha=%s)\n", sum(is.finite(x$cell_meta$dna_content)), x$params$call$alpha %||% "library"))
  if (!is.null(x$cell_meta$cluster))
    cat(sprintf("  clustered: yes (%d clusters)\n", length(unique(stats::na.omit(x$cell_meta$cluster)))))
  invisible(x)
}

#' Subset a splat object by bins (i) and/or cells (j)
#' @param x splat object.
#' @param i bin indices.
#' @param j cell indices, logical, or cell ids.
#' @param ... unused.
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
    shadow_counts        = if (!is.null(x$shadow_counts)) x$shadow_counts[i, j, drop = FALSE] else NULL,
    bin_coords           = x$bin_coords[i, , drop = FALSE],
    cell_meta            = x$cell_meta[j, , drop = FALSE],
    params               = x$params
  )
  # every other bins x cells matrix and every per-cell list is carried over
  nb <- nrow(x$reads); nc <- ncol(x$reads); cn <- x$cell_meta$cell_id
  for (nm in setdiff(names(x), names(out))) {
    v <- x[[nm]]
    if (is.matrix(v) && nrow(v) == nb && ncol(v) == nc) out[[nm]] <- v[i, j, drop = FALSE]
    else if (is.list(v) && !is.data.frame(v) && !is.null(names(v)) && all(names(v) %in% cn)) out[[nm]] <- v[intersect(names(v), cn[j])]
    else out[[nm]] <- v
  }
  if (!is.null(x$params$k_percell) && length(x$params$k_percell) == nc) out$params$k_percell <- x$params$k_percell[j]
  out$params$n_input <- length(j)
  out
}

#' Number of cells, number of bins, cell ids
#' @param x splat object.
#' @name splat-accessors
#' @export
ncells <- function(x) UseMethod("ncells")
#' @export
ncells.splat <- function(x) ncol(x$reads)
#' @rdname splat-accessors
#' @export
nbins <- function(x) UseMethod("nbins")
#' @export
nbins.splat <- function(x) nrow(x$reads)
#' @rdname splat-accessors
#' @export
cell_ids <- function(x) UseMethod("cell_ids")
#' @export
cell_ids.splat <- function(x) x$cell_meta$cell_id

#' Subset a splat object to a set of cells (ids or indices)
#'
#' Convenience wrapper around `[.splat`; use it to split an object holding more than one
#' library before calibrating each library separately.
#' @param sp splat object.
#' @param cells cell ids or indices to keep.
#' @export
splat_subset <- function(sp, cells) {
  if (is.character(cells)) cells <- cells[cells %in% sp$cell_meta$cell_id]
  sp[, cells]
}

.chrom_norm <- function(x) { x <- as.character(x); ifelse(grepl("^chr", x), x, paste0("chr", x)) }

#' Resolve a `cells` argument (NULL, character ids, integer indices, logical) to column indices.
#' @noRd
.resolve_cells <- function(sp, cells) {
  cn <- colnames(sp$reads)
  if (is.null(cells)) return(seq_along(cn))
  if (is.logical(cells)) return(which(cells))
  if (is.character(cells)) { j <- match(cells, cn); if (anyNA(j)) warning(sum(is.na(j)), " cell id(s) not found."); return(j[!is.na(j)]) }
  as.integer(cells)
}
