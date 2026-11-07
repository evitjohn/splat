################################################################################
# R/plot_cell.R -- genome-wide profile of one cell
#
# Three stacked panels on a shared genome axis:
#   1. reads        GC-corrected read ratio per bin (reads_corrected, or raw reads
#                   scaled to median 1 if no correction has been run) with the
#                   segment means from splat_segment()
#   2. overlaps     per-bin overlap ratio k_b = h_b / A_b, with the calibrated
#                   ladder levels B[1 - (1 - alpha)/c] drawn for c = 1..4 when a
#                   calibration is present
#   3. copy number  integer calls from runSplat() as a step line
# Panels that have no data (no segmentation, no calls) are left out.
################################################################################

#' Plot the genome-wide profile of one cell
#'
#' @param sp splat object.
#' @param cell_id cell to plot (a cell id or an index).
#' @param chroms chromosomes shown, in order. Default autosomes + chrX.
#' @param panels which panels to draw, in order: any of "reads", "overlaps", "copy_number".
#'   Panels whose data are missing are skipped.
#' @param point_size,point_alpha bin point styling.
#' @param ylim_reads y limits of the reads panel (ratio scale). Default c(0, 3).
#' @param ylim_overlaps y limits of the overlap-ratio panel. Default c(0, 1.5).
#' @param max_cn copy-number axis ceiling. Default 8.
#' @return a ggplot object (panels combined with facets).
#' @export
plot_cell <- function(sp, cell_id, chroms = paste0("chr", c(1:22, "X")),
                      panels = c("reads", "overlaps", "copy_number"),
                      point_size = 0.6, point_alpha = 0.5, ylim_reads = c(0, 3), ylim_overlaps = c(0, 1.5), max_cn = 8) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
  j <- .resolve_cells(sp, cell_id); if (length(j) != 1) stop("plot_cell() draws one cell; give one cell_id.")
  cid <- colnames(sp$reads)[j]
  bc <- sp$bin_coords; chrom <- .chrom_norm(bc$chrom); L <- as.numeric(sp$params$binsize)
  mask <- as.logical(bc$splat_mask %||% bc$use_bin %||% rep(TRUE, nrow(bc))); mask[is.na(mask)] <- FALSE
  keep <- mask & chrom %in% chroms
  # absolute genome coordinate
  chr_len <- vapply(chroms, function(ch) if (any(chrom == ch)) max(bc$end[chrom == ch]) else 0, numeric(1))
  offset <- c(0, cumsum(chr_len))[seq_along(chroms)]; names(offset) <- chroms
  abspos <- bc$start + offset[chrom]
  r <- as.numeric(sp$reads[, j]); h <- as.numeric(sp$overlaps[, j])
  tb <- as.numeric(sp$mean_fragment_length[, j]); tb[!is.finite(tb)] <- 0; A <- tb * r * (r - 1) / L
  ratio <- if (!is.null(sp$reads_corrected)) as.numeric(sp$reads_corrected[, j]) else r / stats::median(r[keep])
  d <- data.frame(abspos = abspos, chrom = chrom, reads = ratio, overlaps = ifelse(A > 0, h / A, NA_real_),
                  copy_number = if (!is.null(sp$copy_number)) as.numeric(sp$copy_number[, j]) else NA_real_)[keep, ]
  # segment means for the reads panel
  segs <- NULL
  if (!is.null(sp$segment_id)) { sid <- sp$segment_id[keep, j]; ok <- !is.na(sid)
    segs <- do.call(rbind, lapply(split(which(ok), sid[ok]), function(i) data.frame(x0 = min(d$abspos[i]), x1 = max(d$abspos[i]) + L, y = mean(d$reads[i], na.rm = TRUE)))) }
  long <- NULL
  for (p in panels) {
    if (p == "copy_number" && is.null(sp$copy_number)) next
    v <- d[[p]]; if (all(is.na(v))) next
    long <- rbind(long, data.frame(abspos = d$abspos, chrom = d$chrom, panel = p, value = v))
  }
  if (is.null(long)) stop("Nothing to plot for ", cid)
  long$panel <- factor(long$panel, levels = c("reads", "overlaps", "copy_number"), labels = c("reads (GC-corrected ratio)", "overlap ratio h / A", "copy number"))
  lv <- levels(long$panel); pf <- function(x) factor(x, levels = lv)
  long$value[long$panel == lv[1]] <- pmin(long$value[long$panel == lv[1]], ylim_reads[2])
  long$value[long$panel == lv[2]] <- pmin(long$value[long$panel == lv[2]], ylim_overlaps[2])
  long$value[long$panel == lv[3]] <- pmin(long$value[long$panel == lv[3]], max_cn)
  mids <- offset + chr_len / 2
  g <- ggplot2::ggplot(long, ggplot2::aes(x = .data$abspos, y = .data$value)) +
    ggplot2::geom_vline(xintercept = offset[-1], colour = "grey85", linewidth = 0.3) +
    ggplot2::geom_point(size = point_size, alpha = point_alpha, colour = "grey30") +
    ggplot2::facet_grid(panel ~ ., scales = "free_y", switch = "y") +
    ggplot2::scale_x_continuous(breaks = mids, labels = sub("chr", "", chroms), expand = c(0.005, 0)) +
    ggplot2::labs(x = NULL, y = NULL, title = cid, subtitle = .cell_subtitle(sp, j)) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), strip.placement = "outside", strip.text.y.left = ggplot2::element_text(angle = 90))
  if (!is.null(segs) && "reads" %in% panels) {
    segs$panel <- pf(lv[1])
    g <- g + ggplot2::geom_segment(data = segs, ggplot2::aes(x = .data$x0, xend = .data$x1, y = .data$y, yend = .data$y), colour = "firebrick", linewidth = 1, inherit.aes = FALSE)
  }
  cal <- sp$params$calibration
  if (!is.null(cal) && "overlaps" %in% panels && is.finite(cal$alpha) && is.finite(cal$B)) {
    lad <- data.frame(panel = pf(lv[2]), c = 1:4); lad$y <- cal$B * (1 - (1 - cal$alpha) / lad$c)
    g <- g + ggplot2::geom_hline(data = lad, ggplot2::aes(yintercept = .data$y), colour = "steelblue", linetype = "dashed", linewidth = 0.4)
  }
  if ("copy_number" %in% panels && !is.null(sp$copy_number)) {
    cn <- long[long$panel == lv[3], ]
    g <- g + ggplot2::geom_step(data = cn, ggplot2::aes(x = .data$abspos, y = .data$value), colour = "firebrick", linewidth = 0.7)
  }
  g
}

.cell_subtitle <- function(sp, j) {
  cm <- sp$cell_meta[j, ]; parts <- character(0)
  if (!is.null(cm$n_reads)) parts <- c(parts, sprintf("%s fragments", format(cm$n_reads, big.mark = ",")))
  if (!is.null(cm$dna_content) && is.finite(cm$dna_content)) parts <- c(parts, sprintf("DNA content %.2f", cm$dna_content))
  if (!is.null(cm$k_X) && is.finite(cm$k_X)) parts <- c(parts, sprintf("k_X %.3f (%s)", cm$k_X, cm$kx_mode %||% ""))
  if (!is.null(cm$cluster) && !is.na(cm$cluster)) parts <- c(parts, sprintf("cluster %d", cm$cluster))
  paste(parts, collapse = " | ")
}
