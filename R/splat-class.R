# ---- null-coalescing helper -------------------------------------------------
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- constructor ------------------------------------------------------------

#' Create a new splat object
#'
#' @param reads        Numeric matrix (bins x cells) — read/fragment counts.
#' @param overlaps     Numeric matrix (bins x cells) — pairwise overlap counts.
#' @param max_overlaps Numeric matrix (bins x cells) — peak overlap depth.
#' @param mean_isize   Numeric matrix (bins x cells) — mean insert size per bin.
#' @param bin_coords   data.frame with `chrom`, `start`, `end`, `chrlen`.
#' @param cell_meta    data.frame with at least `cell_id`.
#' @param params       Named list of run parameters.
#'
#' @return A validated `splat` object.
#' @export
new_splat <- function(reads, overlaps, max_overlaps, mean_isize,
                      bin_coords, cell_meta, params) {
  obj <- structure(
    list(
      reads        = reads,
      overlaps     = overlaps,
      max_overlaps = max_overlaps,
      mean_isize   = mean_isize,
      bin_coords   = bin_coords,
      cell_meta    = cell_meta,
      params       = params
    ),
    class = "splat"
  )
  validate_splat(obj)
  obj
}

# ---- validator --------------------------------------------------------------

#' @keywords internal
validate_splat <- function(x) {
  required <- c("reads", "overlaps", "max_overlaps", "mean_isize",
                "bin_coords", "cell_meta", "params")
  missing <- setdiff(required, names(x))
  if (length(missing) > 0L) {
    stop("splat object missing: ", paste(missing, collapse = ", "))
  }

  nb <- nrow(x$reads)
  nc <- ncol(x$reads)

  mats <- c("reads", "overlaps", "max_overlaps", "mean_isize")
  for (m in mats) {
    if (!is.matrix(x[[m]])) stop("`", m, "` must be a matrix.")
    if (nrow(x[[m]]) != nb || ncol(x[[m]]) != nc) {
      stop("All signal matrices must have identical dimensions. ",
           "`", m, "` does not match `reads`.")
    }
  }

  if (nrow(x$bin_coords) != nb)
    stop("`bin_coords` rows (", nrow(x$bin_coords), ") != bins (", nb, ").")
  if (nrow(x$cell_meta) != nc)
    stop("`cell_meta` rows (", nrow(x$cell_meta), ") != cells (", nc, ").")
  if (!"cell_id" %in% names(x$cell_meta))
    stop("`cell_meta` must contain a `cell_id` column.")

  invisible(TRUE)
}

# ---- print / summary --------------------------------------------------------

#' @export
print.splat <- function(x, ...) {
  nb <- nrow(x$reads)
  nc <- ncol(x$reads)
  cat(sprintf(
    "splat object: %d cells x %s bins (%s kb)\n",
    nc, format(nb, big.mark = ","), x$params$binsize / 1000
  ))
  cat(sprintf("  genome : %s\n", x$params$genome %||% "not set"))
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
                format(min(rd), big.mark = ","),
                format(max(rd), big.mark = ",")))
    cat(sprintf("Overlaps/cell: median %s  [%s - %s]\n",
                format(median(ov), big.mark = ","),
                format(min(ov), big.mark = ","),
                format(max(ov), big.mark = ",")))
    if ("median_isize" %in% names(x$cell_meta)) {
      is <- x$cell_meta$median_isize
      cat(sprintf("Insert size  : median %.0f bp  [%.0f - %.0f]\n",
                  median(is, na.rm = TRUE),
                  min(is, na.rm = TRUE),
                  max(is, na.rm = TRUE)))
    }
  }
  invisible(x)
}

# ---- subset -----------------------------------------------------------------

#' Subset a splat object by bins (rows) and/or cells (columns)
#'
#' @param x A `splat` object.
#' @param i Row (bin) indices.
#' @param j Column (cell) indices — integer, logical, or character `cell_id`.
#' @param ... Ignored.
#' @return A new `splat` object.
#' @export
`[.splat` <- function(x, i, j, ...) {
  if (missing(i)) i <- seq_len(nrow(x$reads))
  if (missing(j)) j <- seq_len(ncol(x$reads))

  if (is.character(j)) {
    j <- match(j, x$cell_meta$cell_id)
    if (any(is.na(j))) stop("Unknown cell_id(s) in subset.")
  }

  new_splat(
    reads        = x$reads[i, j, drop = FALSE],
    overlaps     = x$overlaps[i, j, drop = FALSE],
    max_overlaps = x$max_overlaps[i, j, drop = FALSE],
    mean_isize   = x$mean_isize[i, j, drop = FALSE],
    bin_coords   = x$bin_coords[i, , drop = FALSE],
    cell_meta    = x$cell_meta[j, , drop = FALSE],
    params       = x$params
  )
}

# ---- accessors --------------------------------------------------------------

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
