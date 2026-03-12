# splat

**SPLAT** — a method to improve copy number calling for tagmentation-based single-cell DNA sequencing.

SPLAT exploits the fact that in tagmentation-based scDNA-seq (no preamplification), fragments from *distinct* DNA copies can overlap but fragments from the *same* copy cannot. This pairwise overlap signal scales quadratically with copy number while read depth scales linearly, breaking the scaling ambiguity that plagues read-depth-only callers.

## Requirements

- [htslib](https://github.com/samtools/htslib) (>= 1.10)
- CMake (>= 3.14) — for the standalone binary
- [Snakemake](https://snakemake.readthedocs.io/) — for the HPC workflow
- R (>= 4.1) + Rcpp — for the R package (optional, only needed for `splat_collect()` and downstream analysis)

```bash
# macOS
brew install htslib cmake

# Ubuntu/Debian
sudo apt-get install libhts-dev cmake

# conda
conda install -c bioconda htslib && conda install cmake snakemake
```

## Quick start

### 1. Build the standalone binary

```bash
git clone https://github.com/evitjohn/splat.git
cd splat
mkdir build && cd build
cmake ..
make
```

This produces `build/splat_process`.

### 2. Run the Snakemake workflow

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

### 3. Collect results in R

```r
# Install the R package (one-time)
devtools::install_github("evitjohn/splat")

library(splat)
sp <- splat_collect("workflow/csv/", genome = "hg38")
sp
#> splat object: 832 cells x 6,188 bins (500 kb)
#>   genome : hg38
summary(sp)
```

### 4. GC & mappability bias correction

```r
sp <- splat_BiasCorrection(sp)
sp
#> splat object: 832 cells x 6,188 bins (500 kb)
#>   genome : hg38
#>   bias corrected: yes (5247 usable bins)
```

### Alternative: process entirely in R (no cmake/snakemake)

```r
library(splat)
bams <- list.files("bams/", "\\.bam$", full.names = TRUE)
sp   <- splat_processBam(bams, genome = "hg38", workers = 8)
sp   <- splat_BiasCorrection(sp)
```

## The `splat` object

| Slot | Type | Description |
|------|------|-------------|
| `reads` | matrix (bins × cells) | Fragment counts |
| `overlaps` | matrix (bins × cells) | Pairwise overlap counts |
| `max_overlaps` | matrix (bins × cells) | Peak overlap depth |
| `mean_isize` | matrix (bins × cells) | Mean insert size per bin |
| `reads_corrected` | matrix (bins × cells) | GC-corrected reads (after `splat_BiasCorrection`) |
| `overlaps_corrected` | matrix (bins × cells) | GC-corrected overlaps (after `splat_BiasCorrection`) |
| `bin_coords` | data.frame | `chrom`, `start`, `end`, `chrlen`, `gc_content`, `mappability`, `use_bin`, ... |
| `cell_meta` | data.frame | `cell_id`, QC stats |
| `params` | list | Run parameters |

```r
sp_clean <- filter_cells(sp, min_reads = 50000)
tidy_df  <- as_tidy(sp)
se       <- as_summarized_experiment(sp)
sp[, 1:10]
sp[sp$bin_coords$chrom == "chr7", ]
```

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
  Step 4: Segmentation (dual-metric consensus CBS)
        │
        ▼
  Step 5: SCCNO — copy number calling (Poisson / Negative Binomial)
```

## Repository structure

```
splat/
├── CMakeLists.txt          # builds standalone splat_process binary
├── src/
│   ├── process_bam.cpp     # core C++ logic (pure, no R dependency)
│   ├── process_bam.h
│   ├── main.cpp            # standalone CLI entry point
│   ├── process_bam_rcpp.cpp  # Rcpp wrapper (R package only)
│   └── RcppExports.cpp
├── workflow/
│   ├── Snakefile           # one rule per cell → CSV
│   └── config.yml          # parameters + paths
├── R/                      # R package
├── configure               # htslib detection for R CMD INSTALL
├── DESCRIPTION
└── NAMESPACE
```

## Citation

Weber, L.L., Tarabichi, M. & Van Loo, P. SPLAT: a method to improve copy number calling for tagmentation-based single-cell DNA sequencing. *In preparation.*

## License

MIT
