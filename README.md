# splat

**Absolute copy number for tagmentation-based single-cell DNA sequencing, from fragment overlaps.**

In amplification-free tagmentation libraries (ACT, DLP+, DNTR-seq), two fragments from *different* copies of a locus can overlap, but two fragments from the *same* copy cannot: Tn5 cuts each molecule into pieces that do not overlap. The rate at which a cell's fragments overlap therefore measures how many copies the fragments came from, independently of read depth. splat combines that overlap signal with read depth in one likelihood to call integer copy number and DNA content per cell, which resolves the 2N-versus-4N ambiguity that read depth alone cannot.

## Install

splat reads BAM files through [htslib](https://www.htslib.org) (version 1.10 or later) and needs R >= 4.1 and a C++17 compiler.

**1. htslib.** Any one of these works:

```sh
sudo apt-get install libhts-dev pkg-config      # Debian / Ubuntu
brew install htslib pkg-config                  # macOS
conda install -c bioconda htslib                # conda
```

or build it from source, following <https://www.htslib.org/download/>:

```sh
tar -xjf htslib-<version>.tar.bz2 && cd htslib-<version>
./configure --prefix=$HOME/htslib && make && make install
```

On a cluster, `module load htslib` (or the samtools module) is usually enough. If no system htslib is available, the Bioconductor package Rhtslib is used instead: `BiocManager::install("Rhtslib")`.

**2. splat.**

```r
install.packages("remotes")
remotes::install_github("evitjohn/splat")                 # add build_vignettes = TRUE to install the vignettes (needs knitr, rmarkdown)
BiocManager::install(c("DNAcopy", "ComplexHeatmap"))   # optional: CBS segmentation, heatmaps
```

During installation, htslib is looked for in this order: `pkg-config`; the environment variables `HTSLIB_INCLUDE`, `HTSLIB_LIBS` and `HTSLIB_LIBDIR`; the prefixes `$HOME/htslib`, `/usr/local`, `/opt/homebrew`, `$CONDA_PREFIX` and `/usr`; then Rhtslib. For an htslib in another location, set the variables before installing:

```sh
export HTSLIB_INCLUDE=/path/to/htslib/include
export HTSLIB_LIBS="-L/path/to/htslib/lib -lhts"
export HTSLIB_LIBDIR=/path/to/htslib/lib
```

## Input

One BAM file per cell: paired-end, coordinate-sorted, indexed, duplicates marked. The library must be tagmentation-based without whole-genome amplification. Reference genomes: hg38 and hg19, at 100 kb, 250 kb, 500 kb or 1 Mb bins.

## Pipeline

One splat object holds one library (one preparation sequenced on one run).

```r
library(splat)
bams <- list.files("bams/", "\\.bam$", full.names = TRUE)

sp <- splat_processBam(bams, genome = "hg38", binsize = 1e6, workers = 8)   # fragments, overlaps, fragment lengths per bin
sp <- splat_crossK(sp)                                                       # overlaps between cells per bin (hotspot screen)
sp <- splat_BiasCorrection(sp)                                               # GC, mappability, blacklist, bin mask
sp <- splat_VS(sp)                                                           # variance-stabilised read track
sp <- splat_segment(sp, method = "pcf")                                      # per-cell segmentation ("pcf", "cbs", "multipcf")
sp <- splat_calibrate(sp, anchor = "chrX", half_split = FALSE)               # library constants alpha, B, beta1
sp <- runSplat(sp, workers = 8)                                              # integer copy number and DNA content per cell
sp <- runClustering(sp)                                                      # subclones from copy-number profiles

plot_heatmap(sp)                      # cells x genome, by cluster
plot_cell(sp, cell_id = "cell_001")   # one cell: reads, overlap ratio, calls
```

Optional: `splat_replication(sp)` adds a replication score and an S-phase flag per cell (hg38 at 500 kb bins; other genomes and bin sizes need a timing profile).

## Calibration

The overlap model has three library constants. **α** is the share of overlaps that does not depend on copy number (ambient DNA, index hopping). **B** is the pair-production scale, close to 1 in PCR-free libraries. **β₁** is the near-duplicate rate, counted from the BAM. α and B cannot be estimated from a cell's own fit, so they are fitted once per library from cells whose copy number is known somewhere in the genome. Which route to use depends on the sample:

| The library has | `anchor =` | Known states used |
|---|---|---|
| male cells, some with one X (not genome-doubled) | `"chrX"` (default) | chrX = 1, modal autosomes = 2; anchor cells found without labels |
| cells known to be diploid (sorted, normal, cell line), male | `"known"` | chrX = 1, modal autosomes = 2, on the cells you declare |
| cells known to be diploid, female | `"known"` with `B_fixed` | modal autosomes = 2 only; B is assumed |
| a clonal one-copy arm (LOH, monosomy), any sex | `"regions"` | that arm = 1, modal autosomes = 2 |
| none of the above | `"external"` | none: α and B are copied from a library of the same protocol and run |

```r
# male sample, no labels
sp <- splat_calibrate(sp, anchor = "chrX", half_split = FALSE)

# known diploid cells of a male sample
anchors <- rbind(data.frame(cell_id = diploid_cells, region = "chrX",            copy_number = 1),
                 data.frame(cell_id = diploid_cells, region = "autosomes_modal", copy_number = 2))
sp      <- splat_calibrate(sp, anchor = "known", anchors = anchors)

# known diploid cells of a female sample
anchors <- data.frame(cell_id = diploid_cells, region = "autosomes_modal", copy_number = 2)
sp      <- splat_calibrate(sp, anchor = "known", anchors = anchors, B_fixed = 1)

# clonal one-copy arms, confirmed from the screen
summarise_one_copy_regions(find_one_copy_regions(sp), ncol(sp$reads))
sp <- splat_calibrate(sp, anchor = "regions", regions = c("chr10p", "chr10q"), half_split = FALSE)

# calibration borrowed from another library of the same run
sp <- splat_calibrate(sp, anchor = "external", calib = sp_other$params$calibration)

sp$params$calibration   # alpha, B, beta1, standard errors, number of anchor cells
```

A sample with no region of known copy number and no library to borrow from cannot be calibrated. `vignette("splat-calibration")` explains each route, its assumptions, and how to check the result.

## What you get

| | |
|---|---|
| `sp$copy_number` | bins × cells integer copy number |
| `sp$cell_meta` | per cell: `dna_content` (autosomal mean copy number), `c_overlap` (copies implied by the overlaps alone), `lambda`, `log_lik`, `ll_reads`, `ll_overlaps`, `k_X`, `kx_mode`, `mapd`, `is_anchor`, `cluster` |
| `sp$cn_calls` | per-cell segment tables: copy number, reads, overlaps, expected overlaps, likelihood parts |
| `sp$params$calibration` | the library's `alpha`, `B`, `beta1` with standard errors and provenance |
| `sp$params$call` | the `runSplat()` settings that produced the calls |
| `sp$cluster_profiles` | consensus copy-number profile per cluster |

`dna_content` is DNA content, not ploidy: a diploid cell in G2 and a genome-doubled cell in G1 both have 4.

## Known limits

- **S phase.** The model has no partial-replication state; replicating cells are over-called. `splat_replication()` flags them but does not correct them.
- **Noisy cells at 4 or more copies.** The overlap signal weakens as coverage becomes uneven, so high-ploidy calls in cells with high MAPD are less reliable. The `runSplat()` options for this (`exposure`, `reads_model`) are still being tuned; see `?runSplat`.
- **Female libraries without a one-copy region.** B has to be assumed, and an error in B passes to α at about the same size.
- **Resolution falls with copy number.** The overlap ratio separates c from c + 1 by (1 − α)/(c(c + 1)), so the overlaps carry little information on the difference between high copy states.

## Documentation

- `vignette("splat")`: the pipeline step by step, what each step writes, and how to read the output
- `vignette("splat-calibration")`: the calibration routes, when to use each, and how to check a calibration
- `vignette("splat-model")`: the likelihood, how α, B and β₁ enter, and how sensitive the calls are to each

Changes between versions are listed in `NEWS.md`.

## Citation

SPLAT: absolute copy number from fragment overlaps in tagmentation-based single-cell DNA sequencing. *In preparation.*

MIT license.
