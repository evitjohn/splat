################################################################################
# R/splat_cluster.R
#
# runClustering()  -- group cells by their copy-number profile (subclones)
# plot_heatmap()   -- cells x genome heatmap of integer copy number, cells ordered
#                     by cluster, with per-cell annotation bars (ComplexHeatmap)
#
# What is clustered: the per-bin integer copy number from runSplat() on masked
# bins, NOT reads/overlaps/ploidy jointly - reads and overlaps are what the copy
# number was computed from, and per-cell scalars (DNA content, k_X, depth) would
# dominate any joint distance. They are shown as annotation bars instead.
#
#   space = "absolute"  integer CN as called. A 4N clone and its 2N parent are far
#                       apart (every bin differs by 2): this is what separates WGD
#                       from non-WGD subclones. Default.
#   space = "relative"  log2(CN / dna_content): profile shape only; a WGD clone
#                       co-clusters with its non-WGD parent.
#
# Features: per-arm median copy number ("arm", default; ~40 features, bin-level noise
# suppressed) or every masked bin ("bin"). chrX is excluded (sex chromosome, not a
# subclone feature). Distance: Euclidean (or Manhattan). Linkage: Ward.D2.
#
# How many clusters: a flat silhouette maximum is a poor criterion here - one far-away
# group (a whole-genome-doubled clone next to its parent) makes k = 2 win however much
# structure the rest has. Default is therefore recursive bisection of the dendrogram: a node is
# split in two when the split's mean silhouette is >= split_silhouette (0.3) and both
# halves have >= min_size cells; otherwise it is a leaf. `k = <int>` cuts the tree flat
# instead. The silhouette-by-k curve is stored either way.
#
# Writes: cell_meta$cluster (integer; NA for cells not clustered), cell_meta$cluster_silhouette,
# sp$cluster_profiles (bins x clusters, per-cluster median CN), sp$params$clustering
# (incl. the silhouette curve and the hclust object).
################################################################################

#' Cluster cells on their copy-number profile
#'
#' @param sp splat object after [runSplat()].
#' @param space "absolute" (default) or "relative"; see file header.
#' @param features "arm" (per-arm median CN, default) or "bin" (every masked bin).
#' @param k number of clusters for a flat cut; NULL (default) = recursive bisection (see file header).
#' @param split_silhouette minimum mean silhouette of a 2-split for it to be accepted (default 0.3).
#' @param max_k largest k on the stored silhouette curve. Default 12.
#' @param min_size smallest cluster allowed: a split producing a smaller part is refused, and with
#'   a flat `k` smaller clusters are merged into the nearest. Default 5.
#' @param min_reads,max_mapd QC: cells below min_reads (masked reads) or above max_mapd are
#'   not clustered (cluster = NA). Defaults 2e5 and NULL (no MAPD filter; MAPD at 1 Mb is
#'   often above the usual 0.3 rule of thumb, which would exclude most of a library).
#' @param max_na_frac bins with more than this fraction of NA across cells are dropped. Default 0.05.
#' @param dist_method "euclidean" (default) or "manhattan".
#' @param linkage hclust method. Default "ward.D2".
#' @param seed for reproducibility of nothing stochastic here; kept for the API.
#' @return the splat object with cluster assignments (see file header).
#' @export
runClustering <- function(sp, space = c("absolute", "relative"), features = c("arm", "bin"), k = NULL,
                          split_silhouette = 0.3, max_k = 12L, min_size = 5L,
                          min_reads = 2e5, max_mapd = NULL, max_na_frac = 0.05,
                          dist_method = c("euclidean", "manhattan"), linkage = "ward.D2", seed = 1) {
  space <- match.arg(space); features <- match.arg(features); dist_method <- match.arg(dist_method)
  if (is.null(sp$copy_number)) stop("No copy_number: run runSplat() first.")
  if (!requireNamespace("cluster", quietly = TRUE)) stop("Package 'cluster' is required.")
  cm <- sp$cell_meta; cn_ids <- colnames(sp$reads)
  nr <- cm$n_reads_masked %||% colSums(sp$reads); mapd <- cm$mapd %||% rep(0, length(cn_ids))
  keep <- is.finite(cm$dna_content) & nr >= min_reads
  if (!is.null(max_mapd)) keep <- keep & (is.na(mapd) | mapd <= max_mapd)
  if (sum(keep) < 4) stop("Fewer than 4 cells pass QC for clustering.")
  mask <- as.logical(sp$bin_coords$splat_mask %||% sp$bin_coords$use_bin); mask[is.na(mask)] <- FALSE
  chrom <- .chrom_norm(sp$bin_coords$chrom); mask <- mask & chrom != "chrX"       # sex chromosome not a subclone feature
  X <- sp$copy_number[mask, keep, drop = FALSE]; X <- matrix(as.numeric(X), nrow(X), ncol(X), dimnames = dimnames(X))
  if (space == "relative") X <- log2(pmax(X, 0.5) / rep(cm$dna_content[keep], each = nrow(X)))
  if (features == "arm") {
    arm <- if (!is.null(sp$bin_coords$arm) && !all(is.na(sp$bin_coords$arm))) paste0(chrom, sp$bin_coords$arm) else chrom
    f <- factor(arm[mask], levels = unique(arm[mask]))
    X <- apply(X, 2, function(v) tapply(v, f, stats::median, na.rm = TRUE)); if (is.null(dim(X))) X <- matrix(X, ncol = sum(keep))
    rownames(X) <- levels(f); colnames(X) <- cn_ids[keep]
  }
  ok_bins <- rowMeans(is.na(X)) <= max_na_frac; X <- X[ok_bins, , drop = FALSE]
  if (any(is.na(X))) { for (i in which(rowSums(is.na(X)) > 0)) { m <- stats::median(X[i, ], na.rm = TRUE); X[i, is.na(X[i, ])] <- m } }
  D <- stats::dist(t(X), method = dist_method); hc <- stats::hclust(D, method = linkage)
  n <- ncol(X)
  ks <- 2:min(max_k, n - 1)
  sil_curve <- data.frame(k = ks, mean_silhouette = vapply(ks, function(kk) mean(cluster::silhouette(stats::cutree(hc, kk), D)[, "sil_width"]), numeric(1)))
  if (is.null(k)) {
    bisect <- function(idx) {
      if (length(idx) < 2 * min_size) return(list(idx))
      Dk <- stats::dist(t(X[, idx, drop = FALSE]), method = dist_method); c2 <- stats::cutree(stats::hclust(Dk, method = linkage), 2)
      if (min(table(c2)) < min_size) return(list(idx))
      if (mean(cluster::silhouette(c2, Dk)[, "sil_width"]) < split_silhouette) return(list(idx))
      c(bisect(idx[c2 == 1]), bisect(idx[c2 == 2]))
    }
    parts <- bisect(seq_len(n)); cl <- integer(n); for (i in seq_along(parts)) cl[parts[[i]]] <- i
  } else cl <- stats::cutree(hc, k)
  # merge tiny clusters into the nearest centroid
  repeat {
    sz <- table(cl); small <- names(sz)[sz < min_size]; if (!length(small) || length(sz) <= 1) break
    cent <- sapply(split(seq_len(n), cl), function(j) rowMeans(X[, j, drop = FALSE]))
    s <- small[1]; j <- which(cl == as.integer(s)); others <- setdiff(colnames(cent), s)
    d <- sapply(others, function(o) sum((rowMeans(X[, j, drop = FALSE]) - cent[, o])^2)); cl[j] <- as.integer(others[which.min(d)])
  }
  # relabel clusters 1..K in order of decreasing size
  cl <- as.integer(factor(cl, levels = names(sort(table(cl), decreasing = TRUE))))
  K <- max(cl); sw <- if (K > 1) cluster::silhouette(cl, D)[, "sil_width"] else rep(NA_real_, n)
  cm$cluster <- NA_integer_; cm$cluster[keep] <- cl; cm$cluster_silhouette <- NA_real_; cm$cluster_silhouette[keep] <- sw
  sp$cell_meta <- cm
  # per-cluster consensus profile (median CN per bin, all masked bins incl. chrX)
  prof <- sapply(seq_len(K), function(g) { j <- which(keep)[cl == g]; apply(sp$copy_number[, j, drop = FALSE], 1, stats::median, na.rm = TRUE) })
  dimnames(prof) <- list(rownames(sp$copy_number), paste0("cluster_", seq_len(K)))
  sp$cluster_profiles <- prof
  sp$params$clustering <- list(space = space, features = features, k = K, k_requested = k, split_silhouette = split_silhouette, max_k = max_k,
                               min_size = min_size, min_reads = min_reads, max_mapd = max_mapd,
                               dist_method = dist_method, linkage = linkage, n_cells = n, n_bins = nrow(X), silhouette = sil_curve,
                               mean_silhouette = mean(sw, na.rm = TRUE), hclust = hc, cell_order = colnames(X)[hc$order], timestamp = format(Sys.time()))
  message(sprintf("runClustering (%s, %s features): %d cells, %d features -> %d clusters (sizes %s; mean silhouette %.2f)", space, features, n, nrow(X), K,
                  paste(table(cl), collapse = "/"), mean(sw, na.rm = TRUE)))
  invisible(sp)
}

#' Per-cluster summary: size, median DNA content, fraction one-X, median reads
#' @param sp splat object after \code{runClustering()}.
#' @export
cluster_summary <- function(sp) {
  cm <- sp$cell_meta[!is.na(sp$cell_meta$cluster), ]
  out <- do.call(rbind, lapply(split(cm, cm$cluster), function(z) data.frame(cluster = z$cluster[1], n = nrow(z),
    dna_content_median = stats::median(z$dna_content, na.rm = TRUE), dna_content_iqr = stats::IQR(z$dna_content, na.rm = TRUE),
    frac_oneX = if (!is.null(z$kx_mode)) mean(z$kx_mode == "oneX", na.rm = TRUE) else NA_real_,
    reads_median = stats::median(z$n_reads_masked %||% z$n_reads, na.rm = TRUE),
    silhouette = mean(z$cluster_silhouette, na.rm = TRUE))))
  rownames(out) <- NULL; out
}

# ------------------------------------------------------------------ heatmap ----

# copy-number colours: diverging blue (loss) <-> red (gain) around a neutral grey at 2 copies
.cn_colors <- function(max_cn = 8) {
  cols <- c(`0` = "#0b3d91", `1` = "#2a78d6", `2` = "#f0efec", `3` = "#f2a79b", `4` = "#e34948", `5` = "#b3211f", `6` = "#7d1414", `7` = "#5a0c0c")
  if (max_cn > 7) for (v in 8:max_cn) cols[as.character(v)] <- "#3b0606"
  cols[seq_len(min(max_cn, length(cols) - 1) + 1)]
}
.cluster_colors <- function(K) {
  base <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")   # fixed order, never cycled
  cols <- if (K <= 8) base[seq_len(K)] else c(base, grDevices::gray.colors(K - 8, 0.35, 0.75))
  stats::setNames(cols, seq_len(K))
}

#' Heatmap of integer copy number, cells by cluster
#'
#' @param sp splat object after [runSplat()] (and normally [runClustering()]).
#' @param cells cells to show (default: all clustered cells; all called cells if not clustered).
#' @param annotate per-cell columns of cell_meta to draw as row annotations. Numeric columns get
#'   a one-hue sequential ramp, character/factor columns a categorical palette.
#' @param max_cn copy numbers above this are shown in the top colour. Default 8.
#' @param order "cluster" (cluster, then the within-cluster dendrogram order; default),
#'   "dendrogram" (global hclust order) or "dna_content".
#' @param chroms chromosomes to show, in order. Default autosomes + chrX.
#' @param show_profiles also draw the per-cluster consensus profiles above the cells. Default TRUE.
#' @param title plot title.
#' @param file if given, the heatmap is written to this PNG/PDF (by extension) instead of drawn.
#' @param width,height,res device size (inches) and resolution for `file`.
#' @return the ComplexHeatmap object (invisibly when `file` is given).
#' @export
plot_heatmap <- function(sp, cells = NULL, annotate = c("cluster", "dna_content", "kx_mode", "n_reads_masked", "mapd"),
                         max_cn = 8, order = c("cluster", "dendrogram", "dna_content"),
                         chroms = paste0("chr", c(1:22, "X")), show_profiles = TRUE,
                         title = sp$params$library_id %||% "SPLAT copy number", file = NULL, width = 12, height = 8, res = 150) {
  order <- match.arg(order)
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) stop("Package 'ComplexHeatmap' is required (Bioconductor).")
  if (is.null(sp$copy_number)) stop("No copy_number: run runSplat() first.")
  cm <- sp$cell_meta; cn_ids <- colnames(sp$reads)
  if (is.null(cells)) cells <- if (!is.null(cm$cluster)) cn_ids[!is.na(cm$cluster)] else cn_ids[is.finite(cm$dna_content)]
  j <- .resolve_cells(sp, cells); cells <- cn_ids[j]
  chrom <- .chrom_norm(sp$bin_coords$chrom)
  mask <- as.logical(sp$bin_coords$splat_mask %||% sp$bin_coords$use_bin); mask[is.na(mask)] <- FALSE
  b <- which(mask & chrom %in% chroms); b <- b[order(match(chrom[b], chroms), sp$bin_coords$start[b])]
  M <- t(sp$copy_number[b, j, drop = FALSE]); M <- pmin(M, max_cn)
  cmj <- cm[j, , drop = FALSE]

  # row order
  if (order == "cluster" && !is.null(cmj$cluster)) {
    co <- sp$params$clustering$cell_order; within <- match(cells, co); within[is.na(within)] <- Inf
    ro <- order(cmj$cluster, within)
  } else if (order == "dendrogram" && !is.null(sp$params$clustering$cell_order)) {
    ro <- order(match(cells, sp$params$clustering$cell_order))
  } else ro <- order(cmj$dna_content)
  M <- M[ro, , drop = FALSE]; cmj <- cmj[ro, , drop = FALSE]

  cn_col <- .cn_colors(max_cn)
  col_fun <- function(x) { x <- pmin(pmax(round(x), 0), max_cn); out <- cn_col[as.character(x)]; out[is.na(out)] <- "#ffffff"; out }
  chr_fac <- factor(chrom[b], levels = chroms[chroms %in% chrom[b]])

  # row annotations
  annotate <- annotate[annotate %in% names(cmj)]
  ann_list <- list(); ann_cols <- list()
  for (a in annotate) {
    v <- cmj[[a]]
    if (a == "cluster") { K <- max(cm$cluster, na.rm = TRUE); v <- factor(v, levels = seq_len(K)); ann_cols[[a]] <- .cluster_colors(K); ann_list[[a]] <- v }
    else if (is.numeric(v)) { rng <- stats::quantile(v, c(0.02, 0.98), na.rm = TRUE); if (!is.finite(rng[1]) || rng[1] == rng[2]) rng <- range(v, na.rm = TRUE) + c(0, 1e-9)
      ann_cols[[a]] <- circlize::colorRamp2(c(rng[1], rng[2]), c("#e8eef9", "#0b3d91")); ann_list[[a]] <- v }
    else { lv <- sort(unique(stats::na.omit(as.character(v)))); pal <- stats::setNames(c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")[seq_along(lv)], lv)
      if (a == "kx_mode") pal <- c(oneX = "#2a78d6", twoX = "#eb6834", intermediate = "#bdbdb5")[lv]
      ann_cols[[a]] <- pal; ann_list[[a]] <- as.character(v) }
  }
  ha <- if (length(ann_list)) do.call(ComplexHeatmap::rowAnnotation, c(ann_list, list(col = ann_cols, annotation_name_gp = grid::gpar(fontsize = 8),
          simple_anno_size = grid::unit(3, "mm"), show_legend = TRUE))) else NULL

  hm <- ComplexHeatmap::Heatmap(M, name = "copy number", col = col_fun, cluster_rows = FALSE, cluster_columns = FALSE,
          show_row_names = FALSE, show_column_names = FALSE, column_split = chr_fac, column_gap = grid::unit(0.6, "mm"),
          column_title_gp = grid::gpar(fontsize = 7), column_title_rot = 0, border = TRUE,
          column_title = if (show_profiles && !is.null(sp$cluster_profiles)) NULL else sub("chr", "", levels(chr_fac)),
          row_split = if (!is.null(cmj$cluster) && order == "cluster") factor(cmj$cluster) else NULL, row_gap = grid::unit(1, "mm"),
          row_title_gp = grid::gpar(fontsize = 8), left_annotation = ha, use_raster = nrow(M) > 300,
          heatmap_legend_param = list(at = seq(0, max_cn), labels = c(seq(0, max_cn - 1), paste0(max_cn, "+")), color_bar = "discrete"))
  main_title <- sprintf("%s: %d cells", title, nrow(M))
  if (show_profiles && !is.null(sp$cluster_profiles)) {
    P <- t(sp$cluster_profiles[b, , drop = FALSE]); P <- pmin(P, max_cn); rownames(P) <- sub("cluster_", "cluster ", rownames(P))
    hp <- ComplexHeatmap::Heatmap(P, name = "profile", col = col_fun, cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = TRUE,
            row_names_gp = grid::gpar(fontsize = 8), show_column_names = FALSE, column_split = chr_fac, column_gap = grid::unit(0.6, "mm"),
            column_title = sub("chr", "", levels(chr_fac)), column_title_gp = grid::gpar(fontsize = 7), column_title_rot = 0,
            border = TRUE, show_heatmap_legend = FALSE, height = grid::unit(4 * nrow(P), "mm"),
            left_annotation = if (length(ann_list)) ComplexHeatmap::rowAnnotation(cluster = factor(seq_len(nrow(P))), col = list(cluster = .cluster_colors(nrow(P))),
                                show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = grid::unit(3, "mm")) else NULL)
    hm <- hp %v% hm
  }
  if (!is.null(file)) {
    ext <- tolower(tools::file_ext(file))
    if (ext == "pdf") grDevices::pdf(file, width = width, height = height) else grDevices::png(file, width = width, height = height, units = "in", res = res)
    on.exit(grDevices::dev.off()); ComplexHeatmap::draw(hm, merge_legend = TRUE, column_title = main_title); return(invisible(hm))
  }
  ComplexHeatmap::draw(hm, merge_legend = TRUE, column_title = main_title); invisible(hm)
}
`%v%` <- function(a, b) ComplexHeatmap::`%v%`(a, b)
