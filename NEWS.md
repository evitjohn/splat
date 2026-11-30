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
