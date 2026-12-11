# The caller on the fixture must reproduce the stored reference copy numbers exactly.
sp  <- readRDS(test_path("fixtures", "cells60.RDS"))
exp <- readRDS(test_path("fixtures", "cells60_expected.RDS"))

test_that("runSplat reproduces the reference copy_number matrix and DNA content", {
  # the reference was produced by the v0.4.0 profile: free scale, no ladder penalty
  s <- splat_calibrate(sp, anchor = "chrX", library_id = "lib1", beta1 = 0.00102, half_split = FALSE, n_boot = 0, verbose = FALSE)
  s <- runSplat(s, scale = "free", ladder_penalty = "none", zero_state = "strict", workers = 1L)
  expect_identical(s$copy_number, exp$copy_number)
  expect_equal(s$cell_meta$dna_content, exp$dna_content)
  expect_equal(s$cell_meta$lambda, exp$lambda)
  expect_equal(s$params$call$alpha, "library")
  expect_true(all(s$cell_meta$alpha_source[is.finite(s$cell_meta$dna_content)] == "library"))
})

test_that("scale = 'overlap' and the ladder penalty only move calls towards the overlap-implied copy number", {
  s <- splat_calibrate(sp, anchor = "chrX", library_id = "lib1", beta1 = 0.00102, half_split = FALSE, n_boot = 0, verbose = FALSE)
  s1 <- runSplat(s, workers = 1L)                                       # defaults: scale = "overlap", ladder_penalty = "states"
  cm <- s1$cell_meta; ok <- is.finite(cm$dna_content)
  expect_equal(s1$params$call$scale, "overlap"); expect_equal(s1$params$call$scale_window, 1.35); expect_equal(s1$params$call$ladder_penalty, "states")
  expect_true(all(is.finite(cm$c_overlap[ok])))
  # every call sits inside the window around c_overlap
  expect_true(all(abs(log(cm$dna_content[ok] / cm$c_overlap[ok])) <= log(1.35) + 0.15))   # dna_content is the bin-weighted mean of integers, the window is on the read-weighted mean
  # cells that changed from the v0.4.0 reference were either outside the window and moved in towards c_overlap,
  # or were inside it and were moved by the ladder penalty (staying inside); none moved out
  ch <- ok & abs(cm$dna_content - exp$dna_content) > 0.1
  expect_gt(sum(ch), 0); expect_lt(sum(ch), 0.15 * sum(ok))
  d_old <- abs(log(exp$dna_content[ch] / cm$c_overlap[ch])); d_new <- abs(log(cm$dna_content[ch] / cm$c_overlap[ch]))
  expect_true(all(d_new < pmax(d_old, log(1.35))))
  # clean one-X anchors: c_overlap ~ 2
  anc <- ok & cm$is_anchor %in% TRUE
  expect_lt(abs(median(cm$c_overlap[anc]) - 2), 0.1)
  # scale = "free" still records c_overlap, and the penalty alone is the only other difference
  s2 <- runSplat(s, scale = "free", workers = 1L)
  expect_true(all(is.finite(s2$cell_meta$c_overlap[is.finite(s2$cell_meta$dna_content)])))
  expect_error(runSplat(s, scale_window = 1), "scale_window")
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

test_that("exposure = 'skew' reduces to the standard model when coverage follows the expectation", {
  # g = 1 - (r - rhat)^2 / r^2 after removing the clean-cell dispersion: exact 1 at r = rhat, floored for c >= 2
  v <- 200 + 200^2 / 40                                            # clean-cell NB variance at rhat = 200
  expect_equal(splat:::.skew_g(200 + sqrt(v), 200, 40), 1)         # a deviation of one clean SD is not skew
  expect_lt(splat:::.skew_g(600, 200, 40), 0.6)                    # 3x excess on one copy: few cross-copy pairs
  expect_gt(splat:::.skew_g(200, 200, 40), 1)                      # below-typical dispersion counts the other way (no truncation)
  # segment floor: more than one copy's worth of reads missing -> c(c-2)/(c-1)^2 of A_s
  A <- c(10, 10, 10); g <- c(-3, -3, -3); f <- c(1L, 1L, 1L)
  expect_equal(splat:::.skew_segment(A, g, f, 2, 30), 0)
  expect_equal(splat:::.skew_segment(A, g, f, 4, 30), 30 * 8 / 9)
  expect_equal(splat:::.skew_segment(A, c(1, 1, 1), f, 2, 30), 30)
})

test_that("exposure = 'skew' runs, records exposure_factor, and leaves clean one-X anchors at 2 copies", {
  s <- splat_calibrate(sp, anchor = "chrX", beta1 = 0.00102, half_split = FALSE, n_boot = 0, verbose = FALSE)
  s0 <- runSplat(s, workers = 1L)
  s1 <- runSplat(s, exposure = "skew", workers = 1L)                      # cell level (default)
  s2 <- runSplat(s, exposure = "skew", skew_level = "segment", workers = 1L)
  cm0 <- s0$cell_meta; cm1 <- s1$cell_meta
  expect_equal(s1$params$call$exposure, "skew"); expect_equal(s1$params$call$skew_level, "cell")
  expect_equal(s2$params$call$skew_level, "segment")
  ok2 <- is.finite(s2$cell_meta$dna_content)
  expect_true(cor(cm1$exposure_factor[ok2], s2$cell_meta$exposure_factor[ok2], method = "spearman") > 0.9)   # the two levels agree on who is skewed
  expect_true(is.finite(s1$params$call$skew_phi0))
  ok <- is.finite(cm1$dna_content)
  expect_true(all(cm1$exposure_factor[ok] > 0 & cm1$exposure_factor[ok] < 1.2))
  anchors <- ok & cm1$is_anchor %in% TRUE
  expect_equal(median(cm1$dna_content[anchors]), 2)
  expect_gt(mean(abs(cm1$dna_content[anchors] - cm0$dna_content[anchors]) < 0.1), 0.9)   # clean cells: no material change
  expect_true(abs(median(cm1$exposure_factor[anchors]) - 1) < 0.03)
  # the standard run is untouched by the new argument
  expect_identical(s0$copy_number, runSplat(s, exposure = "standard", workers = 1L)$copy_number)
})

test_that("reads_model = 're' leaves the nb fit untouched, reduces to it as tau -> 0, and keeps one-X cells at 2", {
  s <- splat_calibrate(sp, anchor = "chrX", library_id = "lib1", beta1 = 0.00102, half_split = FALSE, n_boot = 0, verbose = FALSE)
  s_nb <- runSplat(s, workers = 1L)
  expect_equal(s_nb$params$call$reads_model, "nb"); expect_true(is.na(s_nb$params$call$tau))
  s_0 <- runSplat(s, reads_model = "re", tau = 1e-6, workers = 1L)
  expect_identical(s_0$copy_number, s_nb$copy_number)
  tt <- splat_tau(s); expect_true(is.finite(tt$tau) && tt$tau > 0 && tt$tau < 0.5); expect_gte(tt$n, 10)
  s_re <- suppressMessages(runSplat(s, reads_model = "re", workers = 1L))
  expect_equal(s_re$params$call$tau, tt$tau)
  cm <- s_re$cell_meta; ok <- is.finite(cm$dna_content)
  anc <- cm$is_anchor %in% TRUE & ok
  expect_gte(sum(abs(cm$dna_content[anc] - 2) < 0.5), sum(abs(s_nb$cell_meta$dna_content[anc] - 2) < 0.5))
  expect_lt(mean(abs(cm$dna_content[ok] - s_nb$cell_meta$dna_content[ok]) > 0.5), 0.1)
  expect_error(runSplat(s, reads_model = "re", tau = -1, workers = 1L), "tau")
})

test_that("zero_state = 'ambient' calls near-empty segments 0 and scale = 'match' keeps anchors at 2", {
  s <- splat_calibrate(sp, anchor = "chrX", library_id = "lib1", beta1 = 0.00102, half_split = FALSE, n_boot = 0, verbose = FALSE)
  s0 <- runSplat(s, zero_state = "strict", workers = 1L); s1 <- runSplat(s, workers = 1L)
  expect_equal(s1$params$call$zero_state, "ambient")
  expect_false(any(s0$copy_number == 0, na.rm = TRUE))
  seg <- do.call(rbind, s1$cn_calls); z <- seg[seg$copy_number == 0 & !seg$amplified, ]
  expect_gt(nrow(z), 0)
  med <- vapply(s1$cn_calls, function(x) stats::median(x$reads / x$n_bins), numeric(1))
  expect_true(all(z$reads / z$n_bins < 0.15 * med[z$cell_id]))       # only segments with a small fraction of the cell's depth
  expect_true(all(s1$cell_meta$log_lik >= s0$cell_meta$log_lik - 1e-6, na.rm = TRUE))
  s2 <- runSplat(s, scale = "match", workers = 1L)
  expect_equal(s2$params$call$scale, "match"); expect_equal(s2$params$call$scale_tol, 0.01)
  cm <- s2$cell_meta; anc <- cm$is_anchor %in% TRUE & is.finite(cm$dna_content)
  expect_gte(sum(abs(cm$dna_content[anc] - 2) < 0.25), sum(abs(s1$cell_meta$dna_content[anc] - 2) < 0.25) - 1)
})

test_that("splat_tau: the robust estimate ignores planted copy-number steps, the moment estimate does not", {
  s <- splat_calibrate(sp, anchor = "chrX", library_id = "lib1", beta1 = 0.00102, half_split = FALSE, n_boot = 0, verbose = FALSE)
  anc <- s$cell_meta$cell_id[s$cell_meta$is_anchor %in% TRUE]
  t0 <- splat_tau(s, method = "robust")$tau; expect_identical(splat_tau(s)$method, "moment"); m0 <- splat_tau(s, method = "moment")$tau
  expect_true(is.finite(t0) && is.finite(m0)); expect_lte(t0, m0 + 1e-8)
  s2 <- s; b <- which(sub("^chr", "", as.character(s$bin_coords$chrom)) == "3")                  # a one-copy gain of chr3 in every anchor
  s2$reads[b, anc] <- round(s$reads[b, anc] * 1.5)
  t1 <- splat_tau(s2, method = "robust")$tau; m1 <- splat_tau(s2, method = "moment")$tau
  expect_lt(abs(t1 - t0), 0.02); expect_gt(m1, m0 + 0.03)
})
