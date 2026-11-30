# splat

**Absolute copy number for tagmentation-based single-cell DNA sequencing, from fragment overlaps.**

In amplification-free tagmentation libraries (ACT, DLP+, DNTR-seq), two fragments from *different* copies of a locus can overlap, but two fragments from the *same* copy cannot — Tn5 cuts each molecule once. The rate at which a cell's fragments overlap therefore reads out how many copies the fragments came from, independently of read depth. splat combines that overlap signal with read depth to call integer copy number and DNA content per cell without a ploidy prior, resolving the 2N-vs-4N ambiguity that read-depth-only callers cannot.

## Install

```r
# requires htslib (system install, or the Bioconductor package Rhtslib) and R >= 4.1
remotes::install_github("evitjohn/splat")
BiocManager::install(c("DNAcopy", "ComplexHeatmap"))   # optional: CBS segmentation, heatmaps
```

## Pipeline

```r
library(splat)
bams <- list.files("bams/", "\\.bam$", full.names = TRUE)   # one coordinate-sorted, duplicate-marked, paired-end BAM per cell

sp <- splat_processBam(bams, genome = "hg38", binsize = 1e6, workers = 8)  # fragments, overlaps, fragment lengths per bin
sp <- splat_crossK(sp)                                                      # per-bin cross-cell overlap scale (hotspot screen)
sp <- splat_BiasCorrection(sp)                                              # GC / mappability / blacklist, bin mask
sp <- splat_VS(sp)                                                          # variance-stabilised read track
sp <- splat_segment(sp, method = "pcf")                                     # per-cell segmentation ("pcf", "cbs", "multipcf")
sp <- splat_calibrate(sp, anchor = "chrX")                                  # library constants alpha, B, beta1 from an anchor
sp <- runSplat(sp)                                                          # integer copy number + DNA content per cell
sp <- runClustering(sp)                                                     # subclones from copy-number profiles
sp <- splat_replication(sp)                                                 # optional: replication score and S-phase flag (hg38, 500 kb)

plot_heatmap(sp)                      # cells x genome, by cluster
plot_cell(sp, cell_id = "cell_001")   # one cell: reads, overlap ratio, calls
```

## What you get

| | |
|---|---|
| `sp$copy_number` | bins × cells integer copy number |
| `sp$cell_meta` | per cell: `dna_content`, `lambda`, `k_X`, `kx_mode`, `cluster`, QC (`n_reads`, `mapd`, `mate_fail_frac`, `beta1_cell`) |
| `sp$cn_calls` | per-cell segment tables (copy number, reads, overlaps, likelihoods) |
| `sp$params$calibration` | the library's `alpha`, `B`, `beta1` with standard errors and provenance |
| `sp$cluster_profiles` | consensus copy-number profile per cluster |

## Calibration

The overlap model has three library constants: **α** (fraction of overlaps from foreign templates — ambient DNA and index hopping), **B** (pair-production scale, ≈ 1 for PCR-free libraries) and **β₁** (near-duplicate rate, measured from the BAM). α and B are fitted once per library from cells whose copy number is known somewhere in the genome:

| `anchor =` | needs | when |
|---|---|---|
| `"chrX"` (default) | a male sample with one-X cells | found without labels from the chrX overlap ratio |
| `"regions"` | confirmed one-copy arms (`find_one_copy_regions()`) | female samples with clonal LOH |
| `"known"` | cells with declared states | cell lines, sorted populations |
| `"external"` | a calibrated library from the same protocol **and** run | last resort |

A female sample without a one-copy region has no anchor; `splat_calibrate()` stops and says so rather than guessing.

## Documentation

- `vignette("splat")` — walkthrough of the pipeline and the object
- `vignette("splat-model")` — the likelihood, how α, B and β₁ enter, and how sensitive the calls are to each

## Citation

SPLAT: absolute copy number from fragment overlaps in tagmentation-based single-cell DNA sequencing. *In preparation.*

MIT license.
