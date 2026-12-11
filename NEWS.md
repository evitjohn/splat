# splat 0.4.4

* `splat_tau(method = "robust")`: segments of the anchor cells that lie on another copy-number level are measured
  from that level, so real copy-number steps do not count as noise. `"moment"` remains the default.
* `splat_replication()` and its hg38 500 kb timing profile are carried over unchanged from 0.4.2.
* Documentation: new `vignette("splat-calibration")` on the calibration routes; `vignette("splat")` and the README
  rewritten; install instructions point to <https://www.htslib.org>.
* No default of `runSplat()` or `splat_calibrate()` changed from 0.4.3.

# splat 0.4.3

* `splat_segment()`: single-bin outliers are winsorised around a 5-bin running median per chromosome instead of
  around the cell median. Level shifts of more than 3 noise SDs (deep deletions, high gains, high-depth cells) are
  no longer flattened. This changes the default segmentation.
* `runSplat(zero_state = "ambient")`, the new default: a segment at 0 copies may hold stray reads up to the ambient
  share of the mean depth. `"strict"` gives the earlier behaviour, under which a homozygous deletion with any read
  was called 1.
* `runSplat(reads_model = "re", tau = )`: optional log-normal segment effect on the read mean, integrated out.
  New `splat_tau()` estimates `tau` from the anchor cells. The default stays `"nb"`.
* `runSplat(scale = "match", scale_tol = )`: optional; restricts lambda to values whose calls reproduce `c_overlap`.

# splat 0.4.2

* New `splat_replication()`: per-cell replication score and S-phase flag (`cell_meta$rt_score`, `cell_meta$s_phase`)
  from the agreement of read depth with a replication-timing profile. A profile for hg38 at 500 kb is shipped in
  `inst/extdata`; other genomes and bin sizes need a profile passed as `timing`.
* DNA content of flagged cells is not corrected: the copy-number model has no partial-replication state.
* `runSplat()` is unchanged from 0.4.1.

# splat 0.4.1

* `runSplat()`: the scale of the integer ladder is tied to the cell's overall overlap ratio
  (`scale = "overlap"`, `scale_window`), with a prior on the number of reachable states (`ladder_penalty = "states"`).
  `scale = "free", ladder_penalty = "none"` reproduces 0.4.0. New column `cell_meta$c_overlap`.
* `runSplat(exposure = "skew")`: overlap exposure corrected for uneven sampling of copies in noisy cells.
