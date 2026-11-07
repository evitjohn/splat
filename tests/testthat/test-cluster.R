# Clustering on a called fixture: three planted clones must be recovered.
sp <- readRDS(test_path("fixtures", "cells60.RDS"))
sp <- splat_calibrate(sp, anchor = "chrX", beta1 = 0.00102, half_split = FALSE, n_boot = 0, verbose = FALSE)
sp <- runSplat(sp, workers = 1L)

make_clones <- function(sp) {
  # overwrite the calls with three synthetic clones: diploid, +chr7/-chr10, and the latter doubled
  chrom <- .chrom_norm(sp$bin_coords$chrom); n <- ncol(sp$reads); cn <- sp$copy_number
  base <- rep(2L, nrow(cn)); base[chrom == "chrX"] <- 1L
  clone <- rep(1:3, length.out = n)
  for (j in seq_len(n)) { v <- base; if (clone[j] >= 2) { v[chrom == "chr7"] <- 3L; v[chrom == "chr10"] <- 1L }; if (clone[j] == 3) v <- v * 2L
    v[is.na(cn[, j])] <- NA; cn[, j] <- v }
  sp$copy_number <- cn; sp$cell_meta$dna_content <- c(2, 2.05, 4.1)[clone]; sp$cell_meta$dna_content[!is.finite(sp$cell_meta$lambda)] <- NA
  list(sp = sp, clone = clone)
}

test_that("runClustering recovers three planted clones (absolute space, arm features)", {
  m <- make_clones(sp); s <- runClustering(m$sp, min_reads = 0)
  cl <- s$cell_meta$cluster; ok <- !is.na(cl)
  expect_equal(length(unique(cl[ok])), 3)
  expect_equal(length(unique(paste(cl[ok], m$clone[ok]))), 3)      # one-to-one with the planted clones
  expect_equal(ncol(s$cluster_profiles), 3)
  expect_true(all(c("cluster", "cluster_silhouette") %in% names(s$cell_meta)))
})

test_that("relative space merges the doubled clone with its parent", {
  m <- make_clones(sp); s <- runClustering(m$sp, space = "relative", min_reads = 0)
  cl <- s$cell_meta$cluster; ok <- !is.na(cl)
  expect_equal(length(unique(cl[ok])), 2)
  expect_equal(length(unique(cl[ok & m$clone >= 2])), 1)
})

test_that("a flat k cut and plot_heatmap run", {
  skip_if_not_installed("ComplexHeatmap")
  m <- make_clones(sp); s <- runClustering(m$sp, k = 2, min_reads = 0)
  expect_equal(max(s$cell_meta$cluster, na.rm = TRUE), 2)
  f <- tempfile(fileext = ".png"); plot_heatmap(s, file = f, width = 8, height = 5); expect_true(file.exists(f) && file.size(f) > 1000)
})
