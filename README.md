# splat

**SPLAT** — a method to improve copy number calling for tagmentation-based single-cell DNA sequencing.

SPLAT exploits the fact that in tagmentation-based scDNA-seq (no preamplification), fragments from *distinct* DNA copies can overlap but fragments from the *same* copy cannot. This pairwise overlap signal scales quadratically with copy number while read depth scales linearly, breaking the scaling ambiguity that plagues read-depth-only callers.

## Installation

**Requires:** [htslib](https://github.com/samtools/htslib) (>= 1.10)

```bash
# macOS
brew install htslib

# Ubuntu/Debian
sudo apt-get install libhts-dev

# conda
conda install -c bioconda htslib
```

```r
devtools::install_github("evitjohn/splat")
```

<details>
<summary>htslib in a non-standard location?</summary>

```bash
export HTSLIB_INCLUDE=$HOME/htslib/include
export HTSLIB_LIBS="$HOME/htslib/lib/libhts.a -lz -lbz2 -llzma -lcurl"
R CMD INSTALL splat/
```
</details>

## Quick start

```r
library(splat)

# Process all BAMs in parallel
bams <- list.files("path/to/bams/", "\\.bam$", full.names = TRUE)

sp <- splat_processBam(
  bam_file_list = bams,
  genome        = "hg38",
  workers       = 8
)

sp
#> splat object: 832 cells x 6,188 bins (500 kb)
#>   genome : hg38

summary(sp)
```

### HPC cluster (Snakemake)

```r
# Set up Snakemake workflow from R
splat_setup_snakemake(bams, outdir = "splat_run_01", genome = "hg38")
```

```bash
cd splat_run_01

# Local
snakemake --cores 8

# LSF
snakemake --jobs 100 --cluster "bsub -q medium -n 1 -M 8000 -R 'rusage[mem=8000]' -o logs/{rule}.%J.out"

# SLURM
snakemake --jobs 100 --cluster "sbatch --mem=8G --time=04:00:00 -o logs/{rule}.%j.out"
```

```r
# Collect CSVs into splat object
sp <- splat_collect("splat_run_01/csv/", genome = "hg38")
```

## The `splat` object

| Slot | Type | Description |
|------|------|-------------|
| `reads` | matrix (bins × cells) | Fragment counts |
| `overlaps` | matrix (bins × cells) | Pairwise overlap counts |
| `max_overlaps` | matrix (bins × cells) | Peak overlap depth |
| `mean_isize` | matrix (bins × cells) | Mean insert size per bin |
| `bin_coords` | data.frame | `chrom`, `start`, `end`, `chrlen` |
| `cell_meta` | data.frame | `cell_id`, `bam_path`, QC stats |
| `params` | list | Run parameters |

```r
# QC filter
sp_clean <- filter_cells(sp, min_reads = 50000)

# Subset by cell or chromosome
sp[, 1:10]
sp[sp$bin_coords$chrom == "chr7", ]

# Tidy format for ggplot2
tidy_df <- as_tidy(sp)

# Bioconductor SummarizedExperiment
se <- as_summarized_experiment(sp)
```

## Pipeline overview

```
BAM files (1 per cell)
        │
        ▼
  Step 1: splat_processBam()     Signal extraction (read counts + overlaps)
        │
        ▼
  Step 2: GC & mappability correction
        │
        ▼
  Step 3: Depth normalisation
        │
        ▼
  Step 4: Segmentation (dual-metric consensus CBS)
        │
        ▼
  Step 5: SCCNO — copy number calling (Poisson / Negative Binomial)
```

## Citation

Weber, L.L., Tarabichi, M. & Van Loo, P. SPLAT: a method to improve copy number calling for tagmentation-based single-cell DNA sequencing. *In preparation.*

## License

MIT
