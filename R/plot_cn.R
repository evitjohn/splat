################################################################################
# plot_cn.R
#
# ASCAT-style copy number visualisation for SPLAT
#
# All functions operate on a splat object + cell_id. The internal helper
# .splat_build_sccno_result() assembles the per-cell data into the structure
# expected by the plotting internals.
#
# Public functions (exported):
#   splat_plot_cn_genome()        genome-wide ASCAT-style CN profile
#   splat_plot_cn_chromosome()    single chromosome zoom
#   splat_plot_cn_convergence()   lambda / kappa / ll convergence traces
#   splat_plot_cn_diagnostics()   multi-panel model diagnostics
#   splat_plot_cn_residuals()     read + overlap residuals
#   splat_plot_cn_lambda()        reads vs overlaps lambda comparison
#   splat_plot_cn_uncertainty()   posterior entropy distribution
#
# Internal helpers (not exported):
#   .splat_build_sccno_result()   assembles mock sccno_result from splat object
#   .cn_palette()                 copy number colour palette
################################################################################


# ==============================================================================
# Public functions
# ==============================================================================

#' Genome-wide ASCAT-style copy number profile for one cell
#'
#' Plots integer copy number calls as coloured horizontal segments across the
#' genome. Segment opacity reflects posterior confidence when
#' \code{show_uncertainty = TRUE}.
#'
#' @param sp A \code{splat} object with \code{sp$cn_calls} populated
#'   (after \code{\link{splat_sccno}()}).
#' @param cell_id Character. Cell to plot. Must be present in
#'   \code{sp$cn_calls}.
#' @param chroms Character vector. Chromosomes to include.
#'   Default: autosomes + chrX.
#' @param show_uncertainty Logical. Shade segments by posterior confidence?
#'   Default \code{TRUE}.
#' @param show_cn_labels Logical. Label each segment with its CN value?
#'   Default \code{FALSE}.
#' @param ylim Numeric vector of length 2. Y-axis limits. Default \code{NULL}
#'   (auto-detected from data).
#' @param segment_height Numeric. Line thickness of segments. Default \code{3}.
#'
#' @return A \code{ggplot} object.
#'
#' @examples
#' \dontrun{
#' splat_plot_cn_genome(sp, cell_id = "cell_001")
#' splat_plot_cn_genome(sp, cell_id = "cell_001", show_cn_labels = TRUE,
#'                      ylim = c(0, 10))
#' }
#'
#' @seealso \code{\link{splat_sccno}()}, \code{\link{splat_plot_cn_chromosome}()}
#' @export
splat_plot_cn_genome <- function(sp,
                                  cell_id,
                                  chroms           = paste0("chr", c(1:22, "X")),
                                  show_uncertainty = TRUE,
                                  show_cn_labels   = FALSE,
                                  ylim             = NULL,
                                  segment_height   = 3) {

  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("'ggplot2' is required for CN plots.")

  res  <- .splat_build_sccno_result(sp, cell_id)
  segs <- res$segments
  segs <- segs[segs$chrom %in% chroms, ]

  if (nrow(segs) == 0L)
    stop("No segments found for the requested chromosomes.")

  segs <- .add_cn_abspos(segs, chroms)

  chr_order  <- chroms[chroms %in% unique(segs$chrom)]
  chr_starts <- tapply(segs$abspos_start, segs$chrom, min)[chr_order]
  chr_ends   <- tapply(segs$abspos_end,   segs$chrom, max)[chr_order]
  chr_mids   <- (chr_starts + chr_ends) / 2

  if (is.null(ylim))
    ylim <- c(-0.5, max(segs$copy_number, na.rm = TRUE) + 0.5)

  cn_vals   <- sort(unique(segs$copy_number))
  cn_colors <- .cn_palette(cn_vals)

  segs$alpha_val <- if (show_uncertainty && "cn_posterior_max" %in% names(segs))
    segs$cn_posterior_max else 1.0

  p <- ggplot2::ggplot(segs) +
    ggplot2::geom_segment(
      ggplot2::aes(x     = abspos_start, xend = abspos_end,
                   y     = copy_number,  yend = copy_number,
                   colour = factor(copy_number),
                   alpha  = alpha_val),
      linewidth = segment_height
    ) +
    ggplot2::scale_colour_manual(values = cn_colors,
                                 name   = "Copy Number",
                                 breaks = cn_vals) +
    ggplot2::scale_alpha_continuous(range = c(0.3, 1.0), guide = "none")

  if (show_cn_labels) {
    widths    <- segs$abspos_end - segs$abspos_start
    threshold <- max(widths) * 0.02
    labeled   <- segs[widths > threshold, ]
    if (nrow(labeled) > 0L)
      p <- p + ggplot2::geom_text(
        data    = labeled,
        mapping = ggplot2::aes(x     = (abspos_start + abspos_end) / 2,
                               y     = copy_number + 0.3,
                               label = copy_number),
        size = 3, fontface = "bold", colour = "grey20"
      )
  }

  p +
    ggplot2::geom_vline(xintercept = chr_starts,
                        colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = 2, linetype = "dashed",
                        colour = "darkgreen", linewidth = 0.8, alpha = 0.7) +
    ggplot2::annotate("text",
                      x = min(segs$abspos_start),
                      y = 2, label = "diploid",
                      colour = "darkgreen", hjust = 0, vjust = -0.5, size = 3) +
    ggplot2::scale_x_continuous(
      breaks = chr_mids,
      labels = gsub("chr", "", names(chr_mids)),
      expand = c(0.01, 0.01)
    ) +
    ggplot2::scale_y_continuous(
      breaks = function(lims)
        seq(0, ceiling(lims[2]), by = if (lims[2] > 20) 5 else 1)
    ) +
    ggplot2::coord_cartesian(ylim = ylim) +
    ggplot2::labs(
      title    = paste0(cell_id, " \u2014 Copy Number Profile"),
      subtitle = .cn_subtitle(res),
      x        = "Chromosome",
      y        = "Copy Number"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "grey90", linewidth = 0.3),
      axis.text.x        = ggplot2::element_text(size = 9),
      plot.title         = ggplot2::element_text(face = "bold", size = 13),
      plot.subtitle      = ggplot2::element_text(size = 9, colour = "grey40"),
      legend.position    = "right",
      panel.background   = ggplot2::element_rect(fill = "white", colour = NA),
      plot.background    = ggplot2::element_rect(fill = "white", colour = NA)
    )
}


#' Single-chromosome copy number zoom for one cell
#'
#' @param sp A \code{splat} object with \code{sp$cn_calls} populated.
#' @param cell_id Character. Cell to plot.
#' @param chromosome Character. Chromosome to zoom into (e.g. \code{"chr7"}).
#' @param show_cn_labels Logical. Label segments with CN values? Default
#'   \code{TRUE}.
#' @param show_uncertainty Logical. Shade by posterior confidence? Default
#'   \code{TRUE}.
#' @param segment_height Numeric. Line thickness. Default \code{4}.
#'
#' @return A \code{ggplot} object.
#' @export
splat_plot_cn_chromosome <- function(sp,
                                      cell_id,
                                      chromosome,
                                      show_cn_labels   = TRUE,
                                      show_uncertainty = TRUE,
                                      segment_height   = 4) {

  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("'ggplot2' is required for CN plots.")

  res  <- .splat_build_sccno_result(sp, cell_id)
  segs <- res$segments[res$segments$chrom == chromosome, ]

  if (nrow(segs) == 0L)
    stop("No segments found for chromosome: ", chromosome)

  cn_vals   <- sort(unique(segs$copy_number))
  cn_colors <- .cn_palette(cn_vals)

  segs$alpha_val <- if (show_uncertainty && "cn_posterior_max" %in% names(segs))
    segs$cn_posterior_max else 1.0

  p <- ggplot2::ggplot(segs) +
    ggplot2::geom_segment(
      ggplot2::aes(x     = start, xend = end,
                   y     = copy_number, yend = copy_number,
                   colour = factor(copy_number),
                   alpha  = alpha_val),
      linewidth = segment_height
    ) +
    ggplot2::scale_colour_manual(values = cn_colors, name = "Copy Number") +
    ggplot2::scale_alpha_continuous(range = c(0.3, 1.0), guide = "none")

  if (show_cn_labels)
    p <- p + ggplot2::geom_text(
      ggplot2::aes(x     = (start + end) / 2,
                   y     = copy_number + 0.3,
                   label = copy_number),
      size = 4, fontface = "bold", colour = "grey20"
    )

  p +
    ggplot2::geom_hline(yintercept = 2, linetype = "dashed",
                        colour = "darkgreen", linewidth = 0.8, alpha = 0.7) +
    ggplot2::annotate("text", x = min(segs$start), y = 2,
                      label = "diploid", colour = "darkgreen",
                      hjust = 0, vjust = -0.5, size = 3) +
    ggplot2::scale_x_continuous(
      labels = function(x) sprintf("%.1f Mb", x / 1e6)
    ) +
    ggplot2::scale_y_continuous(
      breaks = function(lims)
        seq(0, ceiling(lims[2]), by = if (lims[2] > 20) 5 else 1)
    ) +
    ggplot2::labs(
      title    = paste0(cell_id, " \u2014 ", chromosome,
                        " Copy Number Profile"),
      subtitle = paste0(nrow(segs), " segments"),
      x        = "Genomic position",
      y        = "Copy Number"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title         = ggplot2::element_text(face = "bold"),
      panel.grid.major.y = ggplot2::element_line(colour = "grey90",
                                                  linewidth = 0.3),
      panel.grid.minor   = ggplot2::element_blank(),
      legend.position    = "right",
      panel.background   = ggplot2::element_rect(fill = "white", colour = NA),
      plot.background    = ggplot2::element_rect(fill = "white", colour = NA)
    )
}


#' Convergence trace plot for one cell
#'
#' Shows log-likelihood, lambda, kappa, and dispersion across coordinate
#' ascent iterations.
#'
#' Note: per-iteration convergence history is not currently stored in the
#' splat object. This function will return \code{NULL} with a message if
#' history is absent.
#'
#' @param sp A \code{splat} object with \code{sp$cn_calls} populated.
#' @param cell_id Character. Cell to plot.
#'
#' @return A patchwork object, or \code{NULL} if history is unavailable.
#' @export
splat_plot_cn_convergence <- function(sp, cell_id) {

  if (!requireNamespace("ggplot2",   quietly = TRUE) ||
      !requireNamespace("patchwork", quietly = TRUE))
    stop("'ggplot2' and 'patchwork' are required.")

  res  <- .splat_build_sccno_result(sp, cell_id)
  conv <- res$convergence

  if (length(conv$log_lik_history) == 0L) {
    message("Per-iteration convergence history is not stored in the splat ",
            "object. Convergence status: converged=", conv$converged,
            ", iterations=", conv$iterations)
    return(invisible(NULL))
  }

  df <- data.frame(
    iteration  = seq_along(conv$log_lik_history),
    log_lik    = conv$log_lik_history,
    lambda     = conv$lambda_history,
    kappa      = conv$kappa_history,
    dispersion = conv$dispersion_history
  )

  p1 <- ggplot2::ggplot(df, ggplot2::aes(x = iteration, y = log_lik)) +
    ggplot2::geom_line(colour = "steelblue", linewidth = 1) +
    ggplot2::geom_point(colour = "steelblue", size = 2) +
    ggplot2::labs(title = "Log-Likelihood", x = "Iteration", y = "ll") +
    ggplot2::theme_minimal()

  p2 <- ggplot2::ggplot(df, ggplot2::aes(x = iteration, y = lambda)) +
    ggplot2::geom_line(colour = "firebrick", linewidth = 1) +
    ggplot2::geom_point(colour = "firebrick", size = 2) +
    ggplot2::geom_hline(yintercept = res$lambda, linetype = "dashed",
                        colour = "darkgreen") +
    ggplot2::labs(title = "Lambda (\u03bb)", x = "Iteration", y = "\u03bb") +
    ggplot2::theme_minimal()

  p3 <- ggplot2::ggplot(df, ggplot2::aes(x = iteration, y = kappa)) +
    ggplot2::geom_line(colour = "darkorange", linewidth = 1) +
    ggplot2::geom_point(colour = "darkorange", size = 2) +
    ggplot2::geom_hline(yintercept = res$kappa, linetype = "dashed",
                        colour = "darkgreen") +
    ggplot2::scale_y_continuous(
      labels = function(x) format(x, scientific = TRUE)) +
    ggplot2::labs(title = "Kappa (\u03ba)", x = "Iteration", y = "\u03ba") +
    ggplot2::theme_minimal()

  has_disp <- !is.null(res$dispersion) && all(is.finite(df$dispersion))

  if (has_disp) {
    p4 <- ggplot2::ggplot(df, ggplot2::aes(x = iteration, y = dispersion)) +
      ggplot2::geom_line(colour = "purple", linewidth = 1) +
      ggplot2::geom_point(colour = "purple", size = 2) +
      ggplot2::geom_hline(yintercept = res$dispersion, linetype = "dashed",
                          colour = "darkgreen") +
      ggplot2::labs(title = "Dispersion (\u03c6)", x = "Iteration",
                    y = "\u03c6") +
      ggplot2::theme_minimal()
    panels <- patchwork::wrap_plots(p1, p2, p3, p4, ncol = 2L)
  } else {
    panels <- patchwork::wrap_plots(p1, p2, p3, ncol = 2L)
  }

  panels + patchwork::plot_annotation(
    title = paste0(cell_id, " \u2014 Convergence")
  )
}


#' Multi-panel model diagnostics for one cell
#'
#' Four-panel plot: CN distribution bar chart, lambda agreement (reads vs
#' overlaps), posterior entropy histogram, and read depth residuals.
#'
#' @param sp A \code{splat} object with \code{sp$cn_calls} populated.
#' @param cell_id Character. Cell to plot.
#'
#' @return A patchwork object.
#' @export
splat_plot_cn_diagnostics <- function(sp, cell_id) {

  if (!requireNamespace("ggplot2",   quietly = TRUE) ||
      !requireNamespace("patchwork", quietly = TRUE))
    stop("'ggplot2' and 'patchwork' are required.")

  res    <- .splat_build_sccno_result(sp, cell_id)
  segs   <- res$segments
  lambda <- res$lambda
  t_eff  <- res$t_eff

  # Panel 1: CN distribution
  p1 <- ggplot2::ggplot(segs, ggplot2::aes(x = factor(copy_number))) +
    ggplot2::geom_bar(fill = "steelblue", alpha = 0.7) +
    ggplot2::labs(title = "Copy Number Distribution",
                  x = "Copy Number", y = "Segments") +
    ggplot2::theme_minimal()

  # Panel 2: Lambda reads vs overlaps (CN >= 2 only)
  seg2 <- segs[!is.na(segs$copy_number) & segs$copy_number >= 2L, ]
  if (nrow(seg2) > 0L) {
    kl              <- if ("kappa_local" %in% names(seg2)) seg2$kappa_local
                       else rep(res$kappa, nrow(seg2))
    kl[is.na(kl)]  <- res$kappa
    seg2$lam_reads  <- seg2$r_seg / (seg2$copy_number * seg2$D_seg)
    h_corr          <- pmax(seg2$h_seg - kl * seg2$D_seg, 0)
    seg2$lam_ov     <- sqrt(h_corr /
      (seg2$copy_number * (seg2$copy_number - 1) * seg2$D_seg * t_eff))

    p2 <- ggplot2::ggplot(seg2,
            ggplot2::aes(x = lam_reads, y = lam_ov,
                         colour = factor(copy_number))) +
      ggplot2::geom_point(alpha = 0.6, size = 1.5) +
      ggplot2::geom_abline(slope = 1, intercept = 0,
                            linetype = "dashed", colour = "grey50") +
      ggplot2::geom_hline(yintercept = lambda, linetype = "dashed",
                           colour = "darkgreen") +
      ggplot2::geom_vline(xintercept = lambda, linetype = "dashed",
                           colour = "darkgreen") +
      ggplot2::labs(title = "\u03bb: Reads vs Overlaps",
                    x = "\u03bb from reads", y = "\u03bb from overlaps",
                    colour = "CN") +
      ggplot2::theme_minimal()
  } else {
    p2 <- ggplot2::ggplot() + ggplot2::theme_void() +
      ggplot2::labs(title = "\u03bb comparison: no CN\u22652 segments")
  }

  # Panel 3: Entropy
  if ("cn_entropy" %in% names(segs)) {
    p3 <- ggplot2::ggplot(segs, ggplot2::aes(x = cn_entropy)) +
      ggplot2::geom_histogram(bins = 30L, fill = "purple", alpha = 0.7) +
      ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed",
                           colour = "red", linewidth = 1) +
      ggplot2::labs(
        title    = "Posterior Entropy",
        subtitle = sprintf("Mean %.3f bits | %d high-uncertainty segments",
                           mean(segs$cn_entropy, na.rm = TRUE),
                           sum(segs$cn_entropy > 0.5, na.rm = TRUE)),
        x = "Entropy (bits)", y = "Count"
      ) +
      ggplot2::theme_minimal()
  } else {
    p3 <- ggplot2::ggplot() + ggplot2::theme_void()
  }

  # Panel 4: Read residuals
  segs$pred_reads <- lambda * segs$copy_number * segs$D_seg
  segs$resid_reads <- segs$r_seg - segs$pred_reads

  p4 <- ggplot2::ggplot(segs,
          ggplot2::aes(x = pred_reads, y = resid_reads)) +
    ggplot2::geom_point(alpha = 0.4, colour = "firebrick", size = 1.2) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
    ggplot2::labs(title = "Read Residuals",
                  x = "Predicted reads", y = "Observed \u2212 Predicted") +
    ggplot2::theme_minimal()

  md <- res$model_diagnostics

  patchwork::wrap_plots(p1, p2, p3, p4, ncol = 2L) +
    patchwork::plot_annotation(
      title    = paste0(cell_id, " \u2014 SCCNO Model Diagnostics"),
      subtitle = sprintf(
        "\u03bb = %.2e  |  \u03ba = %.2e  |  R\u00b2(reads) = %.3f  |  R\u00b2(overlaps) = %.3f",
        lambda, res$kappa,
        md$r2_reads    %||% NA_real_,
        md$r2_overlaps %||% NA_real_
      )
    )
}


#' Read depth and overlap residual plots for one cell
#'
#' Two-panel plot showing observed minus predicted for both read counts
#' (left) and overlap counts (right).
#'
#' @param sp A \code{splat} object with \code{sp$cn_calls} populated.
#' @param cell_id Character. Cell to plot.
#'
#' @return A patchwork object.
#' @export
splat_plot_cn_residuals <- function(sp, cell_id) {

  if (!requireNamespace("ggplot2",   quietly = TRUE) ||
      !requireNamespace("patchwork", quietly = TRUE))
    stop("'ggplot2' and 'patchwork' are required.")

  res    <- .splat_build_sccno_result(sp, cell_id)
  segs   <- res$segments
  lambda <- res$lambda
  t_eff  <- res$t_eff
  kappa  <- res$kappa

  kl             <- if ("kappa_local" %in% names(segs)) segs$kappa_local
                    else rep(kappa, nrow(segs))
  kl[is.na(kl)] <- kappa

  segs$pred_reads    <- lambda * segs$copy_number * segs$D_seg
  segs$resid_reads   <- segs$r_seg - segs$pred_reads
  segs$pred_overlaps <- kl * segs$D_seg +
    lambda^2 * segs$copy_number *
    (segs$copy_number - 1) * segs$D_seg * t_eff
  segs$resid_overlaps <- segs$h_seg - segs$pred_overlaps

  p1 <- ggplot2::ggplot(segs,
          ggplot2::aes(x = pred_reads, y = resid_reads)) +
    ggplot2::geom_point(alpha = 0.5, colour = "steelblue", size = 1.5) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "red") +
    ggplot2::geom_smooth(method = "loess", se = TRUE, colour = "darkblue",
                          formula = y ~ x) +
    ggplot2::labs(title = "Read Depth Residuals",
                  x = "Predicted reads",
                  y = "Observed \u2212 Predicted") +
    ggplot2::theme_minimal()

  p2 <- ggplot2::ggplot(segs,
          ggplot2::aes(x = pred_overlaps, y = resid_overlaps)) +
    ggplot2::geom_point(alpha = 0.5, colour = "darkorange", size = 1.5) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "red") +
    ggplot2::geom_smooth(method = "loess", se = TRUE, colour = "darkred",
                          formula = y ~ x) +
    ggplot2::labs(title = "Overlap Count Residuals",
                  x = "Predicted overlaps",
                  y = "Observed \u2212 Predicted") +
    ggplot2::theme_minimal()

  patchwork::wrap_plots(p1, p2, ncol = 2L) +
    patchwork::plot_annotation(
      title = paste0(cell_id, " \u2014 Model Residuals")
    )
}


#' Lambda comparison: reads vs overlaps for one cell
#'
#' Per-segment lambda estimates from read depth and overlaps for segments
#' with CN >= 2. Points close to the diagonal indicate good agreement between
#' the two signals — a key validation of the SPLAT model.
#'
#' @param sp A \code{splat} object with \code{sp$cn_calls} populated.
#' @param cell_id Character. Cell to plot.
#'
#' @return A \code{ggplot} object.
#' @export
splat_plot_cn_lambda <- function(sp, cell_id) {

  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("'ggplot2' is required.")

  res    <- .splat_build_sccno_result(sp, cell_id)
  segs   <- res$segments
  lambda <- res$lambda
  t_eff  <- res$t_eff

  seg2 <- segs[!is.na(segs$copy_number) & segs$copy_number >= 2L, ]

  if (nrow(seg2) == 0L)
    stop("No segments with CN >= 2 for lambda comparison.")

  kl             <- if ("kappa_local" %in% names(seg2)) seg2$kappa_local
                    else rep(res$kappa, nrow(seg2))
  kl[is.na(kl)] <- res$kappa

  seg2$lam_reads <- seg2$r_seg / (seg2$copy_number * seg2$D_seg)
  h_corr         <- pmax(seg2$h_seg - kl * seg2$D_seg, 0)
  seg2$lam_ov    <- sqrt(h_corr /
    (seg2$copy_number * (seg2$copy_number - 1) * seg2$D_seg * t_eff))

  ggplot2::ggplot(seg2,
    ggplot2::aes(x = lam_reads, y = lam_ov,
                 colour = factor(copy_number))) +
    ggplot2::geom_point(alpha = 0.7, size = 2) +
    ggplot2::geom_abline(slope = 1, intercept = 0,
                          linetype = "dashed", colour = "grey50") +
    ggplot2::geom_hline(yintercept = lambda, linetype = "dashed",
                         colour = "darkgreen") +
    ggplot2::geom_vline(xintercept = lambda, linetype = "dashed",
                         colour = "darkgreen") +
    ggplot2::labs(
      title    = paste0(cell_id,
                        " \u2014 \u03bb: Reads vs Overlaps"),
      subtitle = sprintf("Global \u03bb = %.2e (green lines)", lambda),
      x        = "\u03bb from read depth",
      y        = "\u03bb from overlaps",
      colour   = "Copy Number"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
}


#' Posterior entropy and uncertainty distribution for one cell
#'
#' Two-panel histogram showing CN posterior entropy (bits) and maximum
#' posterior probability across segments. High-entropy segments have
#' uncertain CN calls; segments with max posterior < 0.8 should be
#' interpreted with caution.
#'
#' @param sp A \code{splat} object with \code{sp$cn_calls} populated.
#' @param cell_id Character. Cell to plot.
#'
#' @return A patchwork object.
#' @export
splat_plot_cn_uncertainty <- function(sp, cell_id) {

  if (!requireNamespace("ggplot2",   quietly = TRUE) ||
      !requireNamespace("patchwork", quietly = TRUE))
    stop("'ggplot2' and 'patchwork' are required.")

  res  <- .splat_build_sccno_result(sp, cell_id)
  segs <- res$segments

  if (!"cn_entropy" %in% names(segs))
    stop("No uncertainty information in cn_calls for cell '", cell_id, "'.")

  p1 <- ggplot2::ggplot(segs, ggplot2::aes(x = cn_entropy)) +
    ggplot2::geom_histogram(bins = 30L, fill = "steelblue", alpha = 0.7) +
    ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed",
                         colour = "red", linewidth = 1) +
    ggplot2::annotate("text", x = 0.5, y = Inf,
                      label = "High uncertainty",
                      colour = "red", hjust = -0.1, vjust = 2, size = 3) +
    ggplot2::labs(
      title    = "Posterior Entropy Distribution",
      subtitle = sprintf(
        "Mean entropy: %.3f bits  |  %d high-uncertainty segments (>0.5 bits)",
        mean(segs$cn_entropy, na.rm = TRUE),
        sum(segs$cn_entropy > 0.5, na.rm = TRUE)
      ),
      x = "Entropy (bits)", y = "Count"
    ) +
    ggplot2::theme_minimal()

  p2 <- ggplot2::ggplot(segs, ggplot2::aes(x = cn_posterior_max)) +
    ggplot2::geom_histogram(bins = 30L, fill = "darkgreen", alpha = 0.7) +
    ggplot2::geom_vline(xintercept = 0.8, linetype = "dashed",
                         colour = "red", linewidth = 1) +
    ggplot2::annotate("text", x = 0.8, y = Inf,
                      label = "Confident threshold",
                      colour = "red", hjust = 1.1, vjust = 2, size = 3) +
    ggplot2::labs(
      title = "Maximum Posterior Probability",
      x = "max P(CN | data)", y = "Count"
    ) +
    ggplot2::theme_minimal()

  patchwork::wrap_plots(p1, p2, ncol = 1L) +
    patchwork::plot_annotation(
      title = paste0(cell_id, " \u2014 CN Uncertainty")
    )
}


# ==============================================================================
# Internal helpers
# ==============================================================================

#' Build a mock sccno_result structure from a splat object for one cell
#' @noRd
.splat_build_sccno_result <- function(sp, cell_id) {

  if (!inherits(sp, "splat"))
    stop("'sp' must be a splat object.")
  if (is.null(sp$cn_calls) || length(sp$cn_calls) == 0L)
    stop("sp$cn_calls is empty. Run splat_sccno() first.")
  if (!cell_id %in% sp$cell_meta$cell_id)
    stop("cell_id '", cell_id, "' not found in sp$cell_meta$cell_id.")
  if (!cell_id %in% names(sp$cn_calls))
    stop("No CN calls found for cell '", cell_id, "'.\n",
         "This cell may have failed splat_sccno() — ",
         "check sp$cell_meta$sccno_converged.")

  ci       <- which(sp$cell_meta$cell_id == cell_id)
  meta     <- sp$cell_meta[ci, ]
  segs     <- sp$cn_calls[[cell_id]]
  sccno_p  <- sp$params$sccno

  model_type <- if (!is.null(sccno_p$model))
    ifelse(sccno_p$model == "negbinom", "Negative Binomial", "Poisson")
  else "Unknown"

  lambda     <- meta$lambda     %||% NA_real_
  kappa      <- meta$kappa      %||% 0
  dispersion <- meta$dispersion %||% NA_real_
  t_eff      <- meta$t_eff      %||% 400

  model_diagnostics <- tryCatch(
    .sccno_model_diagnostics(
      segments     = segs,
      lambda       = lambda,
      kappa        = kappa,
      t_eff        = t_eff,
      dispersion   = dispersion,
      use_negbinom = !is.null(sccno_p) && sccno_p$model == "negbinom"
    ),
    error = function(e) list(r2_reads = NA_real_, r2_overlaps = NA_real_,
                              mean_entropy = NA_real_, n_uncertain = NA_integer_,
                              n_segments = nrow(segs))
  )

  structure(
    list(
      segments          = segs,
      lambda            = lambda,
      lambda_init       = lambda,
      kappa             = kappa,
      dispersion        = if (is.finite(dispersion)) dispersion else NULL,
      t_eff             = t_eff,
      log_likelihood    = meta$log_lik %||% NA_real_,
      model_type        = model_type,
      convergence       = list(
        iterations         = as.integer(meta$sccno_iterations %||% NA_integer_),
        converged          = meta$sccno_converged %||% NA,
        log_lik_history    = numeric(0),
        lambda_history     = numeric(0),
        kappa_history      = numeric(0),
        dispersion_history = numeric(0)
      ),
      model_diagnostics = model_diagnostics
    ),
    class = c("sccno_result", "list")
  )
}


#' Add absolute genomic positions to a segment table
#' @noRd
.add_cn_abspos <- function(segs, chroms) {

  chr_order <- chroms[chroms %in% unique(segs$chrom)]
  offsets   <- setNames(numeric(length(chr_order)), chr_order)

  for (i in seq_along(chr_order)[-1L]) {
    prev       <- chr_order[i - 1L]
    offsets[i] <- offsets[i - 1L] + max(segs$end[segs$chrom == prev],
                                         na.rm = TRUE)
  }

  segs$abspos_start <- segs$start
  segs$abspos_end   <- segs$end

  for (chr in chr_order) {
    m <- segs$chrom == chr
    segs$abspos_start[m] <- segs$start[m] + offsets[chr]
    segs$abspos_end[m]   <- segs$end[m]   + offsets[chr]
  }

  segs
}


#' Build the model parameter subtitle string
#' @noRd
.cn_subtitle <- function(res) {

  s <- sprintf("\u03bb = %.2e  |  \u03ba = %.2e  |  t_eff = %.0f bp  |  %d segments",
               res$lambda, res$kappa, res$t_eff,
               nrow(res$segments))

  if (!is.null(res$dispersion) && is.finite(res$dispersion))
    s <- paste0(s, sprintf("  |  \u03c6 = %.1f", res$dispersion))

  s
}


#' Copy number colour palette (ASCAT-style)
#'
#' 0      = dark blue  (homozygous deletion)
#' 1      = light blue (heterozygous deletion)
#' 2      = grey       (diploid)
#' 3-4    = light red  (low gain)
#' 5-10   = red        (moderate gain)
#' >10    = purple     (high amplification)
#'
#' @noRd
.cn_palette <- function(cn_values) {

  cols <- vapply(cn_values, function(cn) {
    if      (cn == 0L)  "#08519c"   # dark blue
    else if (cn == 1L)  "#6baed6"   # light blue
    else if (cn == 2L)  "#d9d9d9"   # grey
    else if (cn <= 4L)  "#fc9272"   # light red
    else if (cn <= 10L) "#de2d26"   # red
    else                "#8856a7"   # purple
  }, character(1L))

  setNames(cols, as.character(cn_values))
}
