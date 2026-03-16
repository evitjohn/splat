# splat

**SPLAT** - a method to improve copy number calling for tagmentation-based single-cell DNA sequencing.

SPLAT exploits the fact that in tagmentation-based scDNA-seq (no preamplification), fragments from *distinct* DNA copies can overlap but fragments from the *same* copy cannot. This pairwise overlap signal scales quadratically with copy number while read depth scales linearly, breaking the scaling ambiguity that plagues read-depth-only callers.

## Pipeline overview

```
BAM files (1 per cell)
        │
        ▼
  Step 1: splat_process / splat_processBam()     Signal extraction
        │
        ▼
  Step 2+3: splat_BiasCorrection()               GC/mappability correction + depth normalisation
        │
        ▼
  Step 3b: splat_VS()                            Freeman-Tukey variance stabilization
        │
        ▼
  Step 4: splat_segment()                        Dual-metric consensus CBS segmentation
        │
        ▼
  Step 5: splat_sccno()                          Copy number calling (Poisson / Negative Binomial)
```

## Requirements

- [htslib](https://github.com/samtools/htslib) (>= 1.10)
- CMake (>= 3.14) — for the standalone binary
- [Snakemake](https://snakemake.readthedocs.io/) — for the HPC workflow
- R (>= 4.1) + Rcpp — for the R package
- [DNAcopy](https://bioconductor.org/packages/DNAcopy/) — for CBS segmentation

```bash
# macOS
brew install htslib cmake

# Ubuntu/Debian
sudo apt-get install libhts-dev cmake

# conda
conda install -c bioconda htslib && conda install cmake snakemake
```

```r
# DNAcopy (Bioconductor)
BiocManager::install("DNAcopy")
```

## Quick start

### 1.A Processing individual cells via Snakemake (HPC)

#### Build the standalone binary

```bash
git clone https://github.com/evitjohn/splat.git
cd splat
mkdir build && cd build
cmake ..
make
```

This produces `build/splat_process`.

#### Run the Snakemake workflow

```bash
cd workflow

# Create BAM manifest (one path per line)
ls /path/to/bams/*.bam > bam_manifest.txt

# Edit config.yml if defaults need changing (binsize, mapq, etc.)

# Run locally
snakemake --cores 8

# Or on a cluster:
snakemake --jobs 100 --cluster "bsub -q medium -n 1 -M 8000 -R 'rusage[mem=8000]' -o logs/{rule}.%J.out"
snakemake --jobs 100 --cluster "sbatch --mem=8G --time=04:00:00 -o logs/{rule}.%j.out"
```

#### Collect results in R

```r
# Install the R package (one-time)
devtools::install_github("evitjohn/splat")

library(splat)
sp <- splat_collect("workflow/csv/", genome = "hg38")
summary(sp)
```

### 1.B Batch processing BAMs in R

```r
library(splat)
bams <- list.files("bams/", "\\.bam$", full.names = TRUE)
sp   <- splat_processBam(bams, genome = "hg38", workers = 8)
```

### 2. GC & mappability bias correction

```r
sp <- splat_BiasCorrection(sp)
```

### 3. Variance stabilization

```r
sp <- splat_VS(sp)
```

### 4. Segmentation

```r
# Default: dual-metric CBS on VST-transformed reads + overlaps
sp <- splat_segment(sp)

# Dual-metric on GC-corrected data (skipping VST)
sp <- splat_segment(sp, reads = "reads_corrected", overlaps = "overlaps_corrected")

# Single-metric: reads only
sp <- splat_segment(sp, overlaps = NULL)

# Single-metric: overlaps only
sp <- splat_segment(sp, reads = NULL)

# Parallel over 8 cores
sp <- splat_segment(sp, workers = 8L)
```

### 5. Copy number calling

```r
# Default: Negative Binomial + kappa estimated
sp <- splat_sccno(sp)

# Poisson model, no background overlap rate
sp <- splat_sccno(sp, model = "poisson", use_kappa = FALSE)

# Parallel over 8 cores
sp <- splat_sccno(sp, workers = 8L)

# Access results
sp$cn_calls[["cell_001"]]    # segment-level CN table
sp$copy_number[, "cell_001"] # bin-level CN vector
sp$cell_meta[, c("cell_id", "lambda", "kappa", "log_lik")]
```

### Visualisation

```r
# Genome-wide CN profile for one cell (reads + overlaps panels stacked)
splat_plot_cell(sp, cell_id = "cell_001")

# Pre-subsetted object
splat_plot_cell(sp[, "cell_001"])
```

## The `splat` object

| Slot | Type | Description |
|------|------|-------------|
| `reads` | matrix (bins × cells) | Raw fragment counts |
| `overlaps` | matrix (bins × cells) | Raw pairwise overlap counts |
| `max_overlaps` | matrix (bins × cells) | Peak overlap depth |
| `mean_isize` | matrix (bins × cells) | Mean insert size per bin |
| `reads_corrected` | matrix (bins × cells) | GC-corrected reads (after `splat_BiasCorrection`) |
| `overlaps_corrected` | matrix (bins × cells) | GC-corrected overlaps (after `splat_BiasCorrection`) |
| `reads_vst` | matrix (bins × cells) | Variance-stabilized reads (after `splat_VS`) |
| `overlaps_vst` | matrix (bins × cells) | Variance-stabilized overlaps (after `splat_VS`) |
| `segment_id` | matrix (bins × cells) | Integer segment membership per bin/cell (after `splat_segment`) |
| `copy_number` | matrix (bins × cells) | Integer copy number per bin/cell (after `splat_sccno`) |
| `bin_coords` | data.frame | `chrom`, `start`, `end`, `chrlen`, `gc_content`, `mappability`, `use_bin`, ... |
| `cell_meta` | data.frame | `cell_id`, QC stats, and (after `splat_sccno`) `lambda`, `kappa`, `dispersion`, `log_lik` |
| `segments` | named list | Per-cell segment tables with `r_seg`, `h_seg`, `D_seg` (after `splat_segment`) |
| `cn_calls` | named list | Per-cell segment tables with `copy_number`, `cn_entropy`, `cn_posterior_max` (after `splat_sccno`) |
| `params` | list | Run parameters for all steps |

## Segmentation modes

`splat_segment()` infers the mode from the `reads` and `overlaps` arguments:

| `reads=` | `overlaps=` | Mode |
|----------|-------------|------|
| assay name | assay name | Dual-metric (default) |
| assay name | `NULL` | Single-metric reads |
| `NULL` | assay name | Single-metric overlaps |

In dual-metric mode, CBS is run independently on both signals. Breakpoints within `proximity_bp` (default 1 Mb) are merged. The `consensus_method` controls which breakpoints are kept:

- `"weighted"` (default) — all breakpoints flagged as `"high"` confidence (both metrics) or `"medium"` (one metric)
- `"intersection"` — only breakpoints detected by both metrics (most conservative)
- `"union"` — all breakpoints from either metric (most sensitive)

## Copy number models

`splat_sccno()` supports four model combinations via two orthogonal arguments:

| `model=` | `use_kappa=` | Description |
|----------|-------------|-------------|
| `"poisson"` | `TRUE` | Poisson reads + overlaps, κ estimated |
| `"poisson"` | `FALSE` | Poisson reads + overlaps, κ = 0 |
| `"negbinom"` | `TRUE` | NegBin reads + overlaps, κ and φ estimated (default) |
| `"negbinom"` | `FALSE` | NegBin reads + overlaps, κ = 0, φ estimated |

## Repository structure

```
splat/
├── CMakeLists.txt              # builds standalone splat_process binary
├── configure                   # htslib detection for R CMD INSTALL
├── DESCRIPTION
├── NAMESPACE
├── src/
│   ├── process_bam.cpp         # core C++ logic (pure, no R dependency)
│   ├── process_bam.h
│   ├── main.cpp                # standalone CLI entry point
│   ├── process_bam_rcpp.cpp    # Rcpp wrapper (R package only)
│   ├── RcppExports.cpp
│   └── Makevars.in             # R build template (excludes main.cpp)
├── R/
│   ├── process_bam.R           # process_bam_r(), bam_to_df()
│   ├── splat_processBam.R      # splat_processBam() — batch via mclapply
│   ├── splat-class.R           # S3 class: new_splat, print, summary, [
│   ├── bias_correction.R       # splat_BiasCorrection()
│   ├── gc_content.R            # GC reference loading (internal)
│   ├── correct_gc.R            # per-cell LOESS correction (internal)
│   ├── variance_stabilize.R    # splat_VS() — Freeman-Tukey
│   ├── segment_cbs.R           # splat_segment() + splat_plot_cell() — CBS segmentation
│   ├── sccno_core.R            # SCCNO algorithm internals
│   ├── sccno.R                 # splat_sccno() — copy number calling
│   ├── hpc.R                   # splat_collect()
│   ├── coerce.R                # as_tidy(), as_summarized_experiment()
│   ├── utils.R                 # filter_cells()
│   └── RcppExports.R
├── workflow/
│   ├── Snakefile               # one rule per cell → CSV
│   └── config.yml              # parameters + paths
├── data-raw/
│   └── build_gc_references.R   # generates pre-computed GC/map/blacklist RDS
├── inst/extdata/               # pre-computed reference files
│   ├── hg38_500kb_gc_map.rds
│   ├── hg38_100kb_gc_map.rds   # ... etc for hg38/hg19 × 100/250/500/1000 kb
│   └── ...
└── README.md                   # this file
```

## Citation

SPLAT: a method to improve copy number calling for tagmentation-based single-cell DNA sequencing. *In preparation.*

## License

MIT
