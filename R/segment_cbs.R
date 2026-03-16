################################################################################
# segment_cbs.R
#
# CBS-based segmentation for SPLAT
#
# Provides:
#   splat_segment()         — public: multi-cell segmentation, stores results
#                             in the splat object
#
# Internal helpers (not exported):
#   .run_cbs_one()          — CBS on a single numeric vector → segment table
#   .extract_breakpoints()  — segment table → per-chromosome breakpoint positions
#   .merge_breakpoints()    — merge two breakpoint sets by proximity
#   .cluster_positions()    — single-linkage position clustering
#   .apply_consensus()      — intersection / union / weighted filter
#   .build_segments()       — consensus breakpoints → segment table with stats
#   .assign_bins_to_segs()  — map every bin to a segment_id (incl. filtered bins)
#   .segment_one_cell()     — orchestrate one cell; returns list(segments, ids)
#
# Reference:
#   Olshen AB et al. (2004) Circular binary segmentation for the analysis
#   of array-based DNA copy number data. Biostatistics 5(4): 557–572.
################################################################################


# ==============================================================================
# Public function
# ==============================================================================

#' CBS segmentation for all cells in a splat object
#'
#' Segments the genome into regions of constant copy number for every cell
#' using Circular Binary Segmentation (CBS). Supports three modes, inferred
#' from the \code{reads} and \code{overlaps} arguments:
#'
#' \describe{
#'   \item{Dual-metric (default)}{Both \code{reads} and \code{overlaps}
#'     provided. CBS is run independently on each signal; breakpoints are
#'     combined using the chosen \code{consensus_method}. True biological
#'     breakpoints are expected to be detected by both metrics; technical
#'     artifacts typically appear in only one.}
#'   \item{Single-metric reads}{\code{overlaps = NULL}. CBS run on reads only.}
#'   \item{Single-metric overlaps}{\code{reads = NULL}. CBS run on overlaps only.}
#' }
#'
#' Any assay name stored in the splat object can be supplied (e.g.,
#' \code{"reads_vst"}, \code{"reads_corrected"}, \code{"overlaps_vst"},
#' \code{"overlaps_corrected"}).
#'
#' @param sp A \code{splat} object. Must have already passed through
#'   \code{splat_BiasCorrection()} (for \code{*_corrected} assays) and/or
#'   \code{splat_VS()} (for \code{*_vst} assays).
#' @param reads Character or \code{NULL}. Name of the assay to use for read
#'   counts. Set to \code{NULL} for overlap-only mode.
#'   Default \code{"reads_vst"}.
#' @param overlaps Character or \code{NULL}. Name of the assay to use for
#'   overlap counts. Set to \code{NULL} for reads-only mode.
#'   Default \code{"overlaps_vst"}.
#' @param consensus_method Character. How to combine breakpoints in dual-metric
#'   mode. One of:
#'   \describe{
#'     \item{\code{"weighted"}}{All breakpoints retained; each flagged as
#'       \code{"high"} confidence (both metrics) or \code{"medium"} (one
#'       metric). Recommended default.}
#'     \item{\code{"intersection"}}{Only breakpoints detected by both metrics.
#'       Most conservative; highest precision.}
#'     \item{\code{"union"}}{All breakpoints from either metric.
#'       Most sensitive; may include artifacts.}
#'   }
#'   Ignored in single-metric mode.
#' @param proximity_bp Integer. Breakpoints within this distance (bp) are
#'   considered the same breakpoint during merging. Default \code{1e6} (1 Mb).
#' @param alpha Numeric. CBS significance threshold for read counts (and for
#'   overlaps when \code{alpha_overlaps} is \code{NULL}). Lower = fewer
#'   breakpoints. Default \code{0.01}.
#' @param alpha_overlaps Numeric or \code{NULL}. CBS significance threshold
#'   for overlaps. Defaults to \code{alpha} when \code{NULL}.
#' @param undo_SD Numeric. Segments whose means differ by less than
#'   \code{undo_SD} × residual SD are merged (read counts, and overlaps when
#'   \code{undo_SD_overlaps} is \code{NULL}). Default \code{1.0}.
#' @param undo_SD_overlaps Numeric or \code{NULL}. \code{undo.SD} for the
#'   overlaps CBS pass. Defaults to \code{undo_SD} when \code{NULL}. A higher
#'   value (e.g., \code{2.0}) reduces over-segmentation in noisier overlap
#'   data.
#' @param min_width Integer. Minimum number of bins per segment. Default
#'   \code{2L}.
#' @param workers Integer. Number of parallel workers via
#'   \code{parallel::mclapply}. Default \code{1L} (sequential).
#' @param verbose Logical. Print per-cell progress messages? Default
#'   \code{FALSE}.
#'
#' @return The input \code{splat} object with two additions:
#'   \describe{
#'     \item{\code{sp$segments}}{Named list (one entry per successfully
#'       segmented cell). Each entry is a \code{data.frame} with columns:
#'       \code{segment_id}, \code{chrom}, \code{start}, \code{end},
#'       \code{num_bins}, \code{r_seg}, \code{h_seg}, \code{D_seg},
#'       and (dual-metric only) \code{reads_mean}, \code{reads_sd},
#'       \code{overlaps_mean}, \code{overlaps_sd}, \code{support},
#'       \code{confidence}; (single-metric) \code{seg_mean}, \code{seg_sd}.}
#'     \item{\code{segment_id} assay}{Integer matrix (bins × cells). Each
#'       element is the segment ID for that bin in that cell. \code{NA} for
#'       cells that failed segmentation.}
#'   }
#'   Segmentation parameters are appended to \code{sp$params$segmentation}.
#'
#' @examples
#' \dontrun{
#' # Default: dual-metric on VST-transformed data
#' sp <- splat_segment(sp)
#'
#' # Dual-metric on GC-corrected (not VST) data
#' sp <- splat_segment(sp, reads = "reads_corrected",
#'                         overlaps = "overlaps_corrected")
#'
#' # Single-metric: reads only
#' sp <- splat_segment(sp, overlaps = NULL)
#'
#' # Single-metric: overlaps only, conservative settings
#' sp <- splat_segment(sp, reads = NULL, alpha = 0.001, undo_SD = 2.0)
#'
#' # Intersection consensus (most conservative)
#' sp <- splat_segment(sp, consensus_method = "intersection")
#'
#' # Parallel over 8 cores
#' sp <- splat_segment(sp, workers = 8L)
#'
#' # Access results
#' sp$segments[["cell_001"]]        # segment table for one cell
#' sp$segment_id                    # bins x cells segment ID matrix
#' }
#'
#' @seealso \code{\link{splat_VS}()}, \code{\link{splat_BiasCorrection}()}
#'
#' @export
splat_segment <- function(sp,
                          reads            = "reads_vst",
                          overlaps         = "overlaps_vst",
                          consensus_method = c("weighted", "intersection", "union"),
                          proximity_bp     = 1e6,
                          alpha            = 0.01,
                          alpha_overlaps   = NULL,
                          undo_SD          = 1.0,
                          undo_SD_overlaps = NULL,
                          min_width        = 2L,
                          workers          = 1L,
                          verbose          = FALSE) {

  # ── Argument checks ──────────────────────────────────────────────────────────

  if (!is_splat(sp)) {
    stop("'sp' must be a splat object.")
  }

  consensus_method <- match.arg(consensus_method)

  if (is.null(reads) && is.null(overlaps)) {
    stop("At least one of 'reads' or 'overlaps' must be non-NULL.")
  }

  # Validate requested assays exist (matrices live at top level of splat object)
  if (!is.null(reads) && !reads %in% names(sp)) {
    stop("Assay '", reads, "' not found in splat object.\n",
         "Available slots: ", paste(names(sp), collapse = ", "))
  }
  if (!is.null(overlaps) && !overlaps %in% names(sp)) {
    stop("Assay '", overlaps, "' not found in splat object.\n",
         "Available slots: ", paste(names(sp), collapse = ", "))
  }

  if (!requireNamespace("DNAcopy", quietly = TRUE)) {
    stop("Package 'DNAcopy' is required for CBS segmentation.\n",
         "Install with: BiocManager::install('DNAcopy')")
  }

  # ── Resolve mode and per-metric parameters ───────────────────────────────────

  dual_mode <- !is.null(reads) && !is.null(overlaps)
  mode_label <- if (dual_mode) "dual" else if (!is.null(reads)) "reads" else "overlaps"

  alpha_ov   <- if (is.null(alpha_overlaps))   alpha   else alpha_overlaps
  undo_SD_ov <- if (is.null(undo_SD_overlaps)) undo_SD else undo_SD_overlaps

  cell_ids  <- sp$cell_meta$cell_id
  n_cells   <- length(cell_ids)
  bin_info  <- sp$bin_coords

  if (verbose) {
    message("splat_segment: ", n_cells, " cells | mode=", mode_label,
            if (dual_mode) paste0(" | consensus=", consensus_method) else "",
            " | workers=", workers)
  }

  # ── Build per-cell data.frames once (shared across workers) ──────────────────
  # Extract only the columns each cell needs; avoids repeatedly subsetting
  # large matrices inside the parallel loop.

  # Matrices live at the top level of the splat object (sp$reads_vst, etc.)
  reads_mat    <- if (!is.null(reads))    sp[[reads]]    else NULL
  overlaps_mat <- if (!is.null(overlaps)) sp[[overlaps]] else NULL

  # Raw count matrices for r_seg / h_seg aggregation
  raw_reads_mat    <- if ("reads"    %in% names(sp)) sp[["reads"]]    else NULL
  raw_overlaps_mat <- if ("overlaps" %in% names(sp)) sp[["overlaps"]] else NULL

  # ── Parallel loop over cells ─────────────────────────────────────────────────

  results <- parallel::mclapply(seq_len(n_cells), function(ci) {

    cell_id <- cell_ids[ci]

    # Assemble per-cell data.frame
    df <- bin_info
    if (!is.null(reads_mat))    df[["__reads__"]]    <- reads_mat[, ci]
    if (!is.null(overlaps_mat)) df[["__overlaps__"]] <- overlaps_mat[, ci]
    if (!is.null(raw_reads_mat))    df[["reads"]]    <- raw_reads_mat[, ci]
    if (!is.null(raw_overlaps_mat)) df[["overlaps"]] <- raw_overlaps_mat[, ci]

    tryCatch(
      .segment_one_cell(
        df               = df,
        cell_id          = cell_id,
        reads_col        = if (!is.null(reads))    "__reads__"    else NULL,
        overlaps_col     = if (!is.null(overlaps)) "__overlaps__" else NULL,
        dual_mode        = dual_mode,
        consensus_method = consensus_method,
        proximity_bp     = proximity_bp,
        alpha_reads      = alpha,
        alpha_overlaps   = alpha_ov,
        undo_SD_reads    = undo_SD,
        undo_SD_overlaps = undo_SD_ov,
        min_width        = min_width,
        verbose          = verbose
      ),
      error = function(e) {
        warning("splat_segment: CBS failed for cell '", cell_id, "': ",
                conditionMessage(e), call. = FALSE)
        NULL
      }
    )

  }, mc.cores = workers)

  names(results) <- cell_ids

  # ── Collect outputs ──────────────────────────────────────────────────────────

  n_bins    <- nrow(bin_info)
  ref_mat   <- if (!is.null(reads_mat)) reads_mat else overlaps_mat

  # segment_id matrix: bins x cells, NA for failed cells
  seg_id_mat <- matrix(NA_integer_, nrow = n_bins, ncol = n_cells,
                       dimnames = list(rownames(ref_mat), cell_ids))

  seg_list <- vector("list", n_cells)
  names(seg_list) <- cell_ids

  n_failed <- 0L
  for (ci in seq_len(n_cells)) {
    res <- results[[ci]]
    if (!is.null(res)) {
      seg_id_mat[, ci] <- res$segment_ids
      seg_list[[ci]]   <- res$segments
    } else {
      n_failed <- n_failed + 1L
    }
  }

  # Drop NULL entries from segment list (failed cells)
  seg_list <- seg_list[!sapply(seg_list, is.null)]

  n_ok <- n_cells - n_failed
  message("splat_segment: ", n_ok, "/", n_cells, " cells segmented successfully",
          if (n_failed > 0) paste0(" (", n_failed, " failed — see warnings)") else "")

  # ── Store results in splat object ────────────────────────────────────────────

  # Store results directly on the splat object (plain list, no add_assay needed)
  sp$segment_id <- seg_id_mat
  sp$segments   <- seg_list

  sp$params$segmentation <- list(
    mode             = mode_label,
    reads_assay      = reads,
    overlaps_assay   = overlaps,
    consensus_method = if (dual_mode) consensus_method else NA_character_,
    proximity_bp     = proximity_bp,
    alpha            = alpha,
    alpha_overlaps   = alpha_ov,
    undo_SD          = undo_SD,
    undo_SD_overlaps = undo_SD_ov,
    min_width        = min_width,
    workers          = workers,
    timestamp        = Sys.time()
  )

  sp
}


# ==============================================================================
# Internal helpers
# ==============================================================================

#' Run CBS on one numeric vector
#'
#' Thin wrapper around \code{DNAcopy::segment()} for a single signal vector
#' aligned with the usable rows of \code{bin_info}.
#'
#' @param bin_info data.frame with columns chrom, start, end, use_bin.
#' @param values Numeric vector aligned to rows of bin_info.
#' @param sample_id Character. Label for DNAcopy.
#' @param alpha,undo_SD,min_width CBS tuning parameters.
#'
#' @return data.frame: chrom, start, end, num_bins, seg_mean, seg_sd
#' @noRd
.run_cbs_one <- function(bin_info, values, sample_id,
                         alpha, undo_SD, min_width) {

  # Filter to usable bins with non-NA values
  keep <- bin_info$use_bin & !is.na(values)

  if (sum(keep) < 10L) {
    stop("Fewer than 10 usable bins available for CBS.")
  }

  df_use  <- bin_info[keep, ]
  vals    <- values[keep]
  maploc  <- (df_use$start + df_use$end) / 2L

  cna <- DNAcopy::CNA(
    genomdat  = vals,
    chrom     = as.character(df_use$chrom),
    maploc    = maploc,
    data.type = "logratio",
    sampleid  = sample_id
  )

  cbs_out <- DNAcopy::segment(
    x           = cna,
    alpha       = alpha,
    min.width   = min_width,
    undo.splits = "sdundo",
    undo.SD     = undo_SD,
    verbose     = 0
  )

  seg_tbl <- cbs_out$output

  # Compute per-segment SD from bin values
  seg_sd <- vapply(seq_len(nrow(seg_tbl)), function(i) {
    s <- seg_tbl[i, ]
    in_seg <- df_use$chrom == s$chrom &
              maploc >= s$loc.start &
              maploc <= s$loc.end
    stats::sd(vals[in_seg], na.rm = TRUE)
  }, numeric(1L))

  data.frame(
    chrom    = seg_tbl$chrom,
    start    = seg_tbl$loc.start,
    end      = seg_tbl$loc.end,
    num_bins = seg_tbl$num.mark,
    seg_mean = seg_tbl$seg.mean,
    seg_sd   = seg_sd,
    stringsAsFactors = FALSE
  )
}


#' Extract internal breakpoints from a segment table
#'
#' @param segments data.frame from .run_cbs_one()
#' @param source Character label ("reads" or "overlaps")
#' @return data.frame: chrom, position, source
#' @noRd
.extract_breakpoints <- function(segments, source) {

  if (nrow(segments) < 2L) {
    return(data.frame(chrom    = character(0),
                      position = numeric(0),
                      source   = character(0),
                      stringsAsFactors = FALSE))
  }

  bp_list <- lapply(unique(segments$chrom), function(chr) {
    s <- segments[segments$chrom == chr, ]
    s <- s[order(s$start), ]
    if (nrow(s) < 2L) return(NULL)
    data.frame(
      chrom    = chr,
      position = s$end[-nrow(s)],   # end of seg i = start of seg i+1
      source   = source,
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, bp_list[!vapply(bp_list, is.null, logical(1L))])
}


#' Single-linkage clustering of genomic positions within a distance threshold
#'
#' @param positions Numeric vector (sorted or unsorted).
#' @param max_dist Numeric. Maximum gap to stay in the same cluster.
#' @return Integer vector of cluster IDs (same length as positions).
#' @noRd
.cluster_positions <- function(positions, max_dist) {

  if (length(positions) == 0L) return(integer(0L))
  if (length(positions) == 1L) return(1L)

  pos      <- sort(positions)
  clusters <- integer(length(pos))
  clusters[1L] <- 1L
  k <- 1L

  for (i in seq(2L, length(pos))) {
    if (pos[i] - pos[i - 1L] > max_dist) k <- k + 1L
    clusters[i] <- k
  }

  # Return in original order
  clusters[order(order(positions))]
}


#' Merge breakpoints from two metrics by proximity
#'
#' @param breaks_reads data.frame from .extract_breakpoints()
#' @param breaks_overlaps data.frame from .extract_breakpoints()
#' @param proximity_bp Numeric.
#' @return data.frame: chrom, position, support, confidence
#' @noRd
.merge_breakpoints <- function(breaks_reads, breaks_overlaps, proximity_bp) {

  all_breaks <- rbind(
    if (nrow(breaks_reads)    > 0L) data.frame(breaks_reads,    metric = "reads",    stringsAsFactors = FALSE) else NULL,
    if (nrow(breaks_overlaps) > 0L) data.frame(breaks_overlaps, metric = "overlaps", stringsAsFactors = FALSE) else NULL
  )

  if (is.null(all_breaks) || nrow(all_breaks) == 0L) {
    return(data.frame(chrom      = character(0),
                      position   = numeric(0),
                      support    = character(0),
                      confidence = character(0),
                      stringsAsFactors = FALSE))
  }

  merged_list <- lapply(unique(all_breaks$chrom), function(chr) {
    cb  <- all_breaks[all_breaks$chrom == chr, ]
    cb  <- cb[order(cb$position), ]
    if (nrow(cb) == 0L) return(NULL)

    clusters <- .cluster_positions(cb$position, proximity_bp)

    cluster_results <- lapply(unique(clusters), function(k) {
      grp     <- cb[clusters == k, ]
      pos     <- stats::median(grp$position)
      metrics <- unique(grp$metric)
      support <- if (length(metrics) == 2L) "both" else metrics
      data.frame(
        chrom      = chr,
        position   = pos,
        support    = support,
        confidence = if (support == "both") "high" else "medium",
        stringsAsFactors = FALSE
      )
    })

    do.call(rbind, cluster_results)
  })

  do.call(rbind, merged_list[!vapply(merged_list, is.null, logical(1L))])
}


#' Apply consensus rule to breakpoint support table
#'
#' @param breakpoint_support data.frame from .merge_breakpoints()
#' @param method One of "weighted", "intersection", "union"
#' @return Filtered data.frame
#' @noRd
.apply_consensus <- function(breakpoint_support, method) {

  if (nrow(breakpoint_support) == 0L) return(breakpoint_support)

  switch(method,
    intersection = breakpoint_support[breakpoint_support$support == "both", ],
    union        = breakpoint_support,
    weighted     = breakpoint_support   # already has confidence column
  )
}


#' Build segment table from consensus breakpoints
#'
#' Computes per-segment statistics (means, SDs) from the signal columns
#' already present in df, plus raw r_seg / h_seg / D_seg for SCCNO.
#'
#' @param df data.frame: bin_info + signal columns + raw reads/overlaps columns
#' @param consensus_breaks data.frame from .apply_consensus()
#' @param reads_col,overlaps_col Character or NULL; signal column names in df
#' @return data.frame of segments with all summary columns
#' @noRd
.build_segments <- function(df, consensus_breaks, reads_col, overlaps_col) {

  chroms <- unique(df$chrom)

  seg_list <- lapply(chroms, function(chr) {

    chr_data   <- df[df$chrom == chr & df$use_bin, ]
    chr_breaks <- if (!is.null(consensus_breaks) && nrow(consensus_breaks) > 0L)
                    consensus_breaks[consensus_breaks$chrom == chr, ]
                  else
                    data.frame(position = numeric(0))

    if (nrow(chr_data) == 0L) return(NULL)

    chr_min <- min(chr_data$start)
    chr_max <- max(chr_data$end)

    boundaries <- if (nrow(chr_breaks) > 0L)
      sort(unique(c(chr_min, chr_breaks$position, chr_max)))
    else
      c(chr_min, chr_max)

    n_seg <- length(boundaries) - 1L

    per_seg <- lapply(seq_len(n_seg), function(i) {

      seg_start <- boundaries[i]
      seg_end   <- boundaries[i + 1L]

      # Bins whose midpoint falls inside [seg_start, seg_end]
      mid   <- (chr_data$start + chr_data$end) / 2
      in_seg <- mid >= seg_start & mid <= seg_end
      bins  <- chr_data[in_seg, ]

      if (nrow(bins) == 0L) return(NULL)

      row <- data.frame(
        chrom    = chr,
        start    = seg_start,
        end      = seg_end,
        num_bins = nrow(bins),
        D_seg    = seg_end - seg_start,
        stringsAsFactors = FALSE
      )

      # Raw counts for SCCNO
      row$r_seg <- if ("reads"    %in% names(bins)) sum(bins$reads,    na.rm = TRUE) else NA_real_
      row$h_seg <- if ("overlaps" %in% names(bins)) sum(bins$overlaps, na.rm = TRUE) else NA_real_

      # Signal summary stats (for whichever metrics are active)
      if (!is.null(reads_col) && reads_col %in% names(bins)) {
        v <- bins[[reads_col]]
        row$reads_mean <- mean(v, na.rm = TRUE)
        row$reads_sd   <- stats::sd(v, na.rm = TRUE)
      }
      if (!is.null(overlaps_col) && overlaps_col %in% names(bins)) {
        v <- bins[[overlaps_col]]
        row$overlaps_mean <- mean(v, na.rm = TRUE)
        row$overlaps_sd   <- stats::sd(v, na.rm = TRUE)
      }

      # Consensus support (populated later for dual mode; NA for single)
      row$support    <- NA_character_
      row$confidence <- NA_character_

      row
    })

    do.call(rbind, per_seg[!vapply(per_seg, is.null, logical(1L))])
  })

  segs <- do.call(rbind, seg_list[!vapply(seg_list, is.null, logical(1L))])
  if (is.null(segs) || nrow(segs) == 0L) {
    stop("No segments produced — check bin filtering and CBS parameters.")
  }

  segs$segment_id <- seq_len(nrow(segs))
  segs
}


#' Annotate segments with breakpoint support
#'
#' After .build_segments(), stamp each segment boundary with the support /
#' confidence from the breakpoint table.
#'
#' @param segments data.frame from .build_segments()
#' @param consensus_breaks data.frame from .apply_consensus()
#' @param proximity_bp Numeric. Tolerance for matching bp position to segment boundary.
#' @return segments with support and confidence columns filled
#' @noRd
.annotate_segment_support <- function(segments, consensus_breaks, proximity_bp) {

  if (is.null(consensus_breaks) || nrow(consensus_breaks) == 0L ||
      nrow(segments) == 0L) return(segments)

  for (chr in unique(segments$chrom)) {
    seg_chr <- segments$chrom == chr
    bp_chr  <- consensus_breaks[consensus_breaks$chrom == chr, ]
    if (nrow(bp_chr) == 0L) next

    # For each segment (except the last on that chr), find the nearest bp
    idx <- which(seg_chr)
    for (ii in idx[-length(idx)]) {
      dist <- abs(bp_chr$position - segments$end[ii])
      nearest <- which.min(dist)
      if (dist[nearest] <= proximity_bp) {
        segments$support[ii]    <- bp_chr$support[nearest]
        segments$confidence[ii] <- bp_chr$confidence[nearest]
      }
    }
  }

  segments
}


#' Assign every bin a segment_id
#'
#' Filtered-out bins (use_bin = FALSE) are assigned to the nearest segment
#' on the same chromosome.
#'
#' @param bin_info data.frame with chrom, start, end, use_bin
#' @param segments data.frame from .build_segments()
#' @return Integer vector length nrow(bin_info)
#' @noRd
.assign_bins_to_segs <- function(bin_info, segments) {

  ids  <- rep(NA_integer_, nrow(bin_info))
  mid  <- (bin_info$start + bin_info$end) / 2

  for (i in seq_len(nrow(segments))) {
    s      <- segments[i, ]
    seg_mid <- (s$start + s$end) / 2
    in_seg  <- bin_info$chrom == s$chrom &
               mid >= s$start & mid <= s$end
    ids[in_seg] <- s$segment_id
  }

  # Nearest-neighbour fill for filtered bins
  for (chr in unique(bin_info$chrom)) {
    chr_idx <- which(bin_info$chrom == chr)
    missing <- chr_idx[is.na(ids[chr_idx])]
    if (length(missing) == 0L) next
    assigned <- chr_idx[!is.na(ids[chr_idx])]
    if (length(assigned) == 0L) next

    for (j in missing) {
      dists   <- abs(mid[assigned] - mid[j])
      ids[j]  <- ids[assigned[which.min(dists)]]
    }
  }

  ids
}


#' Segment a single cell
#'
#' Orchestrates the full CBS pipeline for one cell and returns both the
#' segment table and the bin-level segment ID vector.
#'
#' @param df data.frame: bin_info rows + signal columns (__reads__, __overlaps__)
#'   + raw count columns (reads, overlaps)
#' @param cell_id Character.
#' @param reads_col,overlaps_col Character or NULL.
#' @param dual_mode Logical.
#' @param consensus_method,proximity_bp,alpha_reads,alpha_overlaps,
#'   undo_SD_reads,undo_SD_overlaps,min_width CBS parameters.
#' @param verbose Logical.
#'
#' @return list(segments = data.frame, segment_ids = integer vector)
#' @noRd
.segment_one_cell <- function(df, cell_id,
                               reads_col, overlaps_col,
                               dual_mode,
                               consensus_method, proximity_bp,
                               alpha_reads, alpha_overlaps,
                               undo_SD_reads, undo_SD_overlaps,
                               min_width, verbose) {

  if (verbose) message("  Segmenting cell: ", cell_id)

  if (dual_mode) {

    # ── Dual-metric path ────────────────────────────────────────────────────

    segs_reads <- .run_cbs_one(
      bin_info  = df,
      values    = df[[reads_col]],
      sample_id = paste0(cell_id, "_reads"),
      alpha     = alpha_reads,
      undo_SD   = undo_SD_reads,
      min_width = min_width
    )

    segs_overlaps <- .run_cbs_one(
      bin_info  = df,
      values    = df[[overlaps_col]],
      sample_id = paste0(cell_id, "_overlaps"),
      alpha     = alpha_overlaps,
      undo_SD   = undo_SD_overlaps,
      min_width = min_width
    )

    bp_reads    <- .extract_breakpoints(segs_reads,    "reads")
    bp_overlaps <- .extract_breakpoints(segs_overlaps, "overlaps")

    bp_merged   <- .merge_breakpoints(bp_reads, bp_overlaps, proximity_bp)
    bp_final    <- .apply_consensus(bp_merged, consensus_method)

    segments <- .build_segments(
      df               = df,
      consensus_breaks = bp_final,
      reads_col        = reads_col,
      overlaps_col     = overlaps_col
    )

    segments <- .annotate_segment_support(segments, bp_final, proximity_bp)

  } else {

    # ── Single-metric path ──────────────────────────────────────────────────

    active_col   <- if (!is.null(reads_col)) reads_col else overlaps_col
    active_alpha <- if (!is.null(reads_col)) alpha_reads else alpha_overlaps
    active_SD    <- if (!is.null(reads_col)) undo_SD_reads else undo_SD_overlaps

    segs_single <- .run_cbs_one(
      bin_info  = df,
      values    = df[[active_col]],
      sample_id = cell_id,
      alpha     = active_alpha,
      undo_SD   = active_SD,
      min_width = min_width
    )

    # For single-metric, breakpoints come from one CBS run only
    bp_single <- .extract_breakpoints(segs_single, "single")

    # Reuse .build_segments with a minimal breakpoint table
    bp_for_build <- if (nrow(bp_single) > 0L)
      data.frame(chrom      = bp_single$chrom,
                 position   = bp_single$position,
                 support    = "single",
                 confidence = "single",
                 stringsAsFactors = FALSE)
    else
      data.frame(chrom      = character(0),
                 position   = numeric(0),
                 support    = character(0),
                 confidence = character(0),
                 stringsAsFactors = FALSE)

    segments <- .build_segments(
      df               = df,
      consensus_breaks = bp_for_build,
      reads_col        = reads_col,
      overlaps_col     = overlaps_col
    )

    # Rename generic seg_mean/seg_sd from .run_cbs_one for single-metric output
    # .build_segments computes reads_mean / overlaps_mean already, so add
    # a unified seg_mean column pointing to whichever metric was used
    if (!is.null(reads_col) && "reads_mean" %in% names(segments)) {
      segments$seg_mean <- segments$reads_mean
      segments$seg_sd   <- segments$reads_sd
    } else if (!is.null(overlaps_col) && "overlaps_mean" %in% names(segments)) {
      segments$seg_mean <- segments$overlaps_mean
      segments$seg_sd   <- segments$overlaps_sd
    }
  }

  segment_ids <- .assign_bins_to_segs(df, segments)

  list(segments = segments, segment_ids = segment_ids)
}


# ==============================================================================
# Plotting
# ==============================================================================

#' Plot genome-wide CBS segmentation for a single cell
#'
#' Creates a two-panel genome-wide copy number profile for one cell, with read
#' counts on top and overlap counts below (or a single panel if only one metric
#' was used for segmentation). Segment means are drawn as horizontal lines and
#' are inferred automatically from whichever assay was used in
#' \code{splat_segment()}.
#'
#' @param sp A \code{splat} object that has been through \code{splat_segment()}.
#'   Either pass the full object and supply \code{cell_id}, or subset to a
#'   single cell first (\code{sp[, "cell_001"]}) and omit \code{cell_id}.
#' @param cell_id Character. Cell to plot. Required when \code{sp} contains
#'   more than one cell; ignored when \code{sp} is already a single-cell object.
#' @param chroms Character vector. Chromosomes to include on the x-axis.
#'   Default: autosomes + chrX.
#' @param ylim_reads Numeric vector of length 2. Y-axis limits for the reads
#'   panel. Default \code{NULL} (auto-detected from 1st-99th percentile).
#' @param ylim_overlaps Numeric vector of length 2. Y-axis limits for the
#'   overlaps panel. Default \code{NULL} (auto-detected).
#' @param point_alpha Numeric. Transparency of bin points. Default \code{0.3}.
#' @param point_size Numeric. Size of bin points. Default \code{0.5}.
#' @param show_segments Logical. Overlay segment mean lines? Default \code{TRUE}.
#'
#' @return A \code{patchwork} / \code{ggplot} object. Two panels stacked
#'   vertically when both metrics are present; a single panel otherwise.
#'
#' @examples
#' \dontrun{
#' # Full object + cell_id
#' splat_plot_cell(sp, cell_id = "cell_001")
#'
#' # Pre-subsetted object
#' splat_plot_cell(sp[, "cell_001"])
#'
#' # Override y-axis limits
#' splat_plot_cell(sp, cell_id = "cell_001",
#'                 ylim_reads = c(-2, 4), ylim_overlaps = c(-1, 3))
#' }
#'
#' @seealso \code{\link{splat_segment}()}
#' @export
splat_plot_cell <- function(sp,
                            cell_id       = NULL,
                            chroms        = paste0("chr", c(1:22, "X")),
                            ylim_reads    = NULL,
                            ylim_overlaps = NULL,
                            point_alpha   = 0.3,
                            point_size    = 0.5,
                            show_segments = TRUE) {

  if (!requireNamespace("ggplot2",   quietly = TRUE)) stop("'ggplot2' is required.")
  if (!requireNamespace("patchwork", quietly = TRUE)) stop("'patchwork' is required.")

  # ---- Resolve cell -----------------------------------------------------------

  n_cells <- ncol(sp$reads)

  if (n_cells > 1L) {
    if (is.null(cell_id))
      stop("'sp' contains ", n_cells, " cells. Supply 'cell_id' or subset first.")
    if (!cell_id %in% sp$cell_meta$cell_id)
      stop("cell_id '", cell_id, "' not found in sp$cell_meta$cell_id.")
    sp <- sp[, cell_id]
  } else {
    cell_id <- sp$cell_meta$cell_id
  }

  # ---- Validate segmentation present ------------------------------------------

  if (is.null(sp$segments) || !cell_id %in% names(sp$segments))
    stop("No segmentation results found for cell '", cell_id, "'.\n",
         "Run splat_segment() first, or check if this cell failed segmentation.")

  seg_params <- sp$params$segmentation
  if (is.null(seg_params))
    stop("sp$params$segmentation is missing. Was splat_segment() run?")

  # ---- Determine which assays to plot -----------------------------------------

  reads_assay    <- seg_params$reads_assay
  overlaps_assay <- seg_params$overlaps_assay
  mode           <- seg_params$mode

  has_reads    <- !is.null(reads_assay)    && reads_assay    %in% names(sp)
  has_overlaps <- !is.null(overlaps_assay) && overlaps_assay %in% names(sp)

  # ---- Build bin-level data.frame ---------------------------------------------

  df         <- sp$bin_coords
  df$use_bin <- sp$bin_coords$use_bin

  if (has_reads)    df[["reads_signal"]]    <- sp[[reads_assay]][, 1L]
  if (has_overlaps) df[["overlaps_signal"]] <- sp[[overlaps_assay]][, 1L]

  df <- df[df$chrom %in% chroms, ]
  df <- .add_abspos(df, chroms)

  # ---- Segment table for this cell --------------------------------------------

  segs <- sp$segments[[cell_id]]
  segs <- segs[segs$chrom %in% chroms, ]
  segs <- .add_seg_abspos(segs, df, chroms)

  reads_seg_col    <- .infer_seg_col(segs, "reads")
  overlaps_seg_col <- .infer_seg_col(segs, "overlaps")

  # ---- Title ------------------------------------------------------------------

  mode_label <- switch(mode,
    dual     = "Dual-metric CBS",
    reads    = "Single-metric CBS (reads)",
    overlaps = "Single-metric CBS (overlaps)",
    "CBS"
  )

  # ---- Chromosome reference positions -----------------------------------------

  chr_starts <- tapply(df$abspos, df$chrom, min)
  chr_mids   <- tapply(df$abspos, df$chrom,
                       function(x) (min(x) + max(x)) / 2)

  # ---- Build panels -----------------------------------------------------------

  plots <- list()

  if (has_reads) {
    plots[["reads"]] <- .build_cn_panel(
      df            = df,
      segs          = segs,
      signal_col    = "reads_signal",
      seg_mean_col  = reads_seg_col,
      chr_starts    = chr_starts,
      chr_mids      = chr_mids,
      ylim          = ylim_reads,
      point_alpha   = point_alpha,
      point_size    = point_size,
      show_segments = show_segments,
      y_label       = .assay_label(reads_assay),
      seg_colour    = "firebrick",
      is_bottom     = !has_overlaps
    )
  }

  if (has_overlaps) {
    plots[["overlaps"]] <- .build_cn_panel(
      df            = df,
      segs          = segs,
      signal_col    = "overlaps_signal",
      seg_mean_col  = overlaps_seg_col,
      chr_starts    = chr_starts,
      chr_mids      = chr_mids,
      ylim          = ylim_overlaps,
      point_alpha   = point_alpha,
      point_size    = point_size,
      show_segments = show_segments,
      y_label       = .assay_label(overlaps_assay),
      seg_colour    = "dodgerblue",
      is_bottom     = TRUE
    )
  }

  # ---- Combine ----------------------------------------------------------------

  combined <- if (length(plots) == 2L)
    patchwork::wrap_plots(plots[["reads"]], plots[["overlaps"]], ncol = 1L)
  else
    plots[[1L]]

  combined + patchwork::plot_annotation(
    title = paste0(cell_id, " | ", mode_label),
    theme = ggplot2::theme(
      plot.title = ggplot2::element_text(size = 13, face = "bold", hjust = 0)
    )
  )
}


# ------------------------------------------------------------------------------
# Internal plotting helpers
# ------------------------------------------------------------------------------

#' Add absolute genomic position to a bin data.frame
#' @noRd
.add_abspos <- function(df, chroms) {
  chr_order <- chroms[chroms %in% unique(df$chrom)]
  offsets   <- setNames(numeric(length(chr_order)), chr_order)

  for (i in seq_along(chr_order)[-1L]) {
    prev         <- chr_order[i - 1L]
    offsets[i]   <- offsets[i - 1L] + max(df$end[df$chrom == prev], na.rm = TRUE)
  }

  df$abspos <- df$start
  for (chr in chr_order)
    df$abspos[df$chrom == chr] <- df$start[df$chrom == chr] + offsets[chr]

  df
}

#' Apply chromosome offsets to a segment table
#' @noRd
.add_seg_abspos <- function(segs, df_with_abspos, chroms) {
  chr_order <- chroms[chroms %in% unique(df_with_abspos$chrom)]
  offsets   <- setNames(numeric(length(chr_order)), chr_order)

  for (i in seq_along(chr_order)[-1L]) {
    prev       <- chr_order[i - 1L]
    offsets[i] <- offsets[i - 1L] +
      max(df_with_abspos$end[df_with_abspos$chrom == prev], na.rm = TRUE)
  }

  segs$abspos_start <- segs$start
  segs$abspos_end   <- segs$end

  for (chr in chr_order) {
    m <- segs$chrom == chr
    if (any(m)) {
      segs$abspos_start[m] <- segs$start[m] + offsets[chr]
      segs$abspos_end[m]   <- segs$end[m]   + offsets[chr]
    }
  }
  segs
}

#' Infer which column in the segment table holds the mean for a given metric
#'
#' Preference order: reads_mean / overlaps_mean (dual-metric output),
#' then seg_mean (single-metric fallback).
#' @noRd
.infer_seg_col <- function(segs, metric) {
  candidate <- paste0(metric, "_mean")
  if (candidate %in% names(segs) && !all(is.na(segs[[candidate]])))
    return(candidate)
  if ("seg_mean" %in% names(segs))
    return("seg_mean")
  NULL
}

#' Convert an assay name to a human-readable y-axis label
#'
#' reads_vst          -> "Reads (VST)"
#' overlaps_vst       -> "Overlaps (VST)"
#' reads_corrected    -> "Reads (GC-corrected)"
#' overlaps_corrected -> "Overlaps (GC-corrected)"
#' reads              -> "Reads (raw)"
#' overlaps           -> "Overlaps (raw)"
#' @noRd
.assay_label <- function(assay_name) {
  if (is.null(assay_name)) return("Signal")

  metric <- if (grepl("^reads",    assay_name)) "Reads"
            else if (grepl("^overlaps", assay_name)) "Overlaps"
            else assay_name

  transform <- if (grepl("vst$",       assay_name)) "VST"
               else if (grepl("corrected$", assay_name)) "GC-corrected"
               else "raw"

  paste0(metric, " (", transform, ")")
}

#' Build one genome-wide copy number panel
#' @noRd
.build_cn_panel <- function(df, segs, signal_col, seg_mean_col,
                             chr_starts, chr_mids,
                             ylim, point_alpha, point_size,
                             show_segments, y_label, seg_colour,
                             is_bottom) {

  df_use <- df[df$use_bin & !is.na(df[[signal_col]]), ]

  if (is.null(ylim)) {
    vals <- df_use[[signal_col]]
    q01  <- stats::quantile(vals, 0.01, na.rm = TRUE)
    q99  <- stats::quantile(vals, 0.99, na.rm = TRUE)
    pad  <- 0.1 * (q99 - q01)
    ylim <- c(q01 - pad, q99 + pad)
  }

  p <- ggplot2::ggplot() +
    ggplot2::geom_point(
      data    = df_use,
      mapping = ggplot2::aes(x = abspos, y = .data[[signal_col]]),
      alpha   = point_alpha,
      size    = point_size,
      colour  = "grey40"
    )

  if (show_segments && !is.null(seg_mean_col) && nrow(segs) > 0L)
    p <- p + ggplot2::geom_segment(
      data    = segs,
      mapping = ggplot2::aes(x    = abspos_start, xend = abspos_end,
                             y    = .data[[seg_mean_col]],
                             yend = .data[[seg_mean_col]]),
      colour    = seg_colour,
      linewidth = 1.2
    )

  p <- p +
    ggplot2::geom_vline(xintercept = chr_starts,
                        colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = 0,
                        linetype = "dashed", colour = "grey30",
                        linewidth = 0.4) +
    ggplot2::coord_cartesian(ylim = ylim) +
    ggplot2::labs(
      x = if (is_bottom) "Chromosome" else NULL,
      y = y_label
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor   = ggplot2::element_blank(),
      axis.text.x  = if (is_bottom) ggplot2::element_text(size = 8)
                     else ggplot2::element_blank(),
      axis.ticks.x = if (is_bottom) ggplot2::element_line()
                     else ggplot2::element_blank()
    )

  if (is_bottom)
    p <- p + ggplot2::scale_x_continuous(
      breaks = chr_mids,
      labels = gsub("chr", "", names(chr_mids))
    )

  p
}
