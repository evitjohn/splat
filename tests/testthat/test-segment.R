# Synthetic object: 3 chromosomes x 100 bins, 6 cells, known breakpoints.
make_synth <- function(seed = 1) {
  set.seed(seed); nb <- 300; nc <- 6
  bc <- data.frame(chrom = rep(c("chr1", "chr2", "chrX"), each = 100), start = rep(seq(1, by = 1e6, length.out = 100), 3))
  bc$end <- bc$start + 1e6 - 1; bc$use_bin <- TRUE; bc$use_bin[c(10, 150, 151)] <- FALSE
  cn <- matrix(2, nb, nc); cn[41:100, ] <- 3; cn[201:300, ] <- 1            # chr1 gain from bin 41, chrX one copy
  cn[120:160, 1:3] <- 4                                                    # chr2 gain in cells 1-3 only
  reads <- matrix(rpois(nb * nc, cn * 100), nb, nc, dimnames = list(NULL, paste0("c", 1:nc)))
  sp <- structure(list(reads = reads, overlaps = matrix(rpois(nb * nc, 2), nb, nc, dimnames = dimnames(reads)),
    max_overlaps = reads, mean_fragment_length = matrix(250, nb, nc, dimnames = dimnames(reads)), t_eff = reads,
    bin_coords = bc, cell_meta = data.frame(cell_id = colnames(reads)), params = list(genome = "hg38", binsize = 1e6)), class = "splat")
  sp$reads_corrected <- sweep(reads, 2, apply(reads, 2, median), "/")
  sp
}

test_that("PCF recovers the planted breakpoints and never drops a cell", {
  sp <- splat_VS(make_synth(), transform = "ft_counts")
  s <- splat_segment(sp, method = "pcf", gamma = 50)
  expect_equal(ncol(s$segment_id), 6); expect_false(any(is.na(s$segment_id[s$bin_coords$use_bin, ])))
  expect_false(any(s$cell_meta$segmentation_fallback))
  seg1 <- s$segments[["c1"]]; seg6 <- s$segments[["c6"]]
  expect_true(any(seg1$chrom == "chr1" & abs(seg1$start - 40e6 - 1) <= 1e6))     # chr1 breakpoint at bin 41
  expect_equal(sum(seg6$chrom == "chr2"), 1)                                       # no chr2 gain in cell 6
  expect_gte(sum(seg1$chrom == "chr2"), 3)                                         # gain in cell 1 -> 3 segments on chr2
  expect_true(all(s$segment_id[!s$bin_coords$use_bin, ] > 0))                       # masked-out bins take a neighbour's id
})

test_that("CBS and multiPCF run through the same interface", {
  skip_if_not_installed("DNAcopy")
  sp <- splat_VS(make_synth(), transform = "ft_counts")
  s <- splat_segment(sp, method = "cbs")
  expect_equal(s$params$segmentation$method, "cbs"); expect_false(any(is.na(s$segment_id[s$bin_coords$use_bin, ])))
  sp$cell_meta$grp <- rep(c("a", "b"), each = 3)
  m <- splat_segment(sp, method = "multipcf", groups = "grp")
  expect_true(all(m$segment_id[, 1] == m$segment_id[, 2]))                         # shared breakpoints within group
  expect_gte(sum(m$segments[["c1"]]$chrom == "chr2"), 3); expect_equal(sum(m$segments[["c6"]]$chrom == "chr2"), 1)
})

test_that("a cell with no usable signal gets whole-chromosome segments, flagged", {
  sp <- splat_VS(make_synth(), transform = "ft_counts"); sp$reads_vst[, 2] <- NA
  s <- splat_segment(sp, method = "pcf")
  expect_true(s$cell_meta$segmentation_fallback[2])
  expect_equal(nrow(s$segments[["c2"]]), 3)
})
