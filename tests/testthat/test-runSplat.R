# The caller on the fixture must reproduce the stored reference copy numbers exactly.
sp  <- readRDS(test_path("fixtures", "cells60.RDS"))
exp <- readRDS(test_path("fixtures", "cells60_expected.RDS"))

test_that("runSplat reproduces the reference copy_number matrix and DNA content", {
  s <- splat_calibrate(sp, anchor = "chrX", library_id = "lib1", beta1 = 0.00102, half_split = FALSE, n_boot = 0, verbose = FALSE)
  s <- runSplat(s, workers = 1L)
  expect_identical(s$copy_number, exp$copy_number)
  expect_equal(s$cell_meta$dna_content, exp$dna_content)
  expect_equal(s$cell_meta$lambda, exp$lambda)
  expect_equal(s$params$call$alpha, "library")
  expect_true(all(s$cell_meta$alpha_source[is.finite(s$cell_meta$dna_content)] == "library"))
})

test_that("alpha = 'cell' uses alpha_cell for one-X cells and the library value elsewhere", {
  s <- splat_calibrate(sp, anchor = "chrX", beta1 = 0.00102, half_split = FALSE, n_boot = 0, verbose = FALSE)
  s <- runSplat(s, alpha = "cell", workers = 1L)
  cm <- s$cell_meta; ok <- is.finite(cm$dna_content)
  expect_true(all(cm$alpha_source[ok & is.finite(cm$alpha_cell)] == "cell"))
  expect_true(all(cm$alpha_source[ok & !is.finite(cm$alpha_cell)] == "library"))
  expect_equal(cm$alpha_used[ok & is.finite(cm$alpha_cell)], cm$alpha_cell[ok & is.finite(cm$alpha_cell)])
})

test_that("a cell without segments is called on whole chromosomes, not dropped", {
  s <- splat_calibrate(sp, anchor = "chrX", beta1 = 0.00102, half_split = FALSE, n_boot = 0, verbose = FALSE)
  s <- runSplat(s, workers = 1L)
  noseg <- colSums(is.na(sp$segment_id)) == nrow(sp$segment_id)
  expect_true(any(noseg))
  expect_true(all(s$cell_meta$fallback_segments[noseg & is.finite(s$cell_meta$dna_content)]))
})
