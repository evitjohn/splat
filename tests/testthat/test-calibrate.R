# Calibration on the 60-cell fixture must reproduce the stored reference values exactly
# (reference implementation, half_split = FALSE, beta1 fixed).
sp  <- readRDS(test_path("fixtures", "cells60.RDS"))
exp <- readRDS(test_path("fixtures", "cells60_expected.RDS"))

test_that("chrX anchor calibration reproduces the stored reference", {
  s <- splat_calibrate(sp, anchor = "chrX", library_id = "lib1", beta1 = 0.00102, half_split = FALSE, n_boot = 0, verbose = FALSE)
  cal <- s$params$calibration
  expect_equal(cal$alpha, exp$alpha, tolerance = 1e-12)
  expect_equal(cal$B, exp$B, tolerance = 1e-12)
  expect_equal(cal$n_anchor, exp$n_anchor)
  expect_equal(s$cell_meta$k_X, exp$k_X)
  expect_equal(s$cell_meta$alpha_cell, exp$alpha_cell)
  expect_true(all(c("is_hotspot", "is_par", "splat_mask") %in% names(s$bin_coords)))
  expect_equal(sum(s$bin_coords$is_hotspot), 17)
  expect_equal(cal$beta1_source, "fixed_user_value")
})

test_that("known-state calibration on the same anchors agrees with the chrX ladder", {
  s0 <- splat_calibrate(sp, anchor = "chrX", beta1 = 0.00102, half_split = FALSE, n_boot = 0, verbose = FALSE)
  anc <- s0$cell_meta$cell_id[s0$cell_meta$is_anchor]
  anchors <- rbind(data.frame(cell_id = anc, region = "chrX", copy_number = 1),
                   data.frame(cell_id = anc, region = "autosomes_modal", copy_number = 2))
  s1 <- splat_calibrate(sp, anchor = "known", anchors = anchors, beta1 = 0.00102, half_split = FALSE, n_boot = 0, verbose = FALSE)
  expect_equal(s1$params$calibration$alpha, s0$params$calibration$alpha, tolerance = 1e-8)
  expect_equal(s1$params$calibration$B, s0$params$calibration$B, tolerance = 1e-8)
  expect_equal(s1$params$calibration$method, "ladder_declared_states")
})

test_that("external calibration is attached and flagged", {
  s <- splat_calibrate(sp, anchor = "external", calib = list(alpha = 0.04, B = 1.0, beta1 = 0.001), half_split = FALSE, n_boot = 0, verbose = FALSE)
  expect_equal(s$params$calibration$alpha, 0.04)
  expect_true(s$params$calibration$external)
})

test_that("too few anchors stops with the one-copy screen in the message", {
  s <- sp[, 1:12]
  expect_error(splat_calibrate(s, anchor = "chrX", half_split = FALSE, n_boot = 0, verbose = FALSE), "anchor cells")
})
