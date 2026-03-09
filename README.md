# splat

**SPLAT** - a method to improve copy number calling for tagmentation-based single-cell DNA sequencing

## Overview

Given a set of BAM files (one per cell), `splat_processBam()` extracts per-bin read counts, pairwise fragment overlaps, max overlap depth, and mean insert size in parallel, returning a structured S3 `splat` object:

| Slot | Type | Description |
|------------------|------------------|------------------------------------|
| `reads` | matrix (bins × cells) | Read/fragment counts |
| `overlaps` | matrix (bins × cells) | Pairwise overlap counts |
| `max_overlaps` | matrix (bins × cells) | Peak overlap depth |
| `mean_isize` | matrix (bins × cells) | Mean insert size per bin |
| `bin_coords` | data.frame | `chrom`, `start`, `end`, `chrlen` |
| `cell_meta` | data.frame | `cell_id`, `bam_path`, `n_reads`, `n_overlaps`, `median_isize` |
| `params` | list | `genome`, `binsize`, `mapq`, `max_isize`, `tn5_trim`, ... |

## Installation

### Prerequisites

**htslib** (\>= 1.10) must be installed:

``` bash
# macOS
brew install htslib

# Ubuntu/Debian
sudo apt-get install libhts-dev

# conda
conda install -c bioconda htslib

# From source
cd ~ && git clone https://github.com/samtools/htslib.git
cd htslib && make && make install prefix=$HOME/htslib
```

### Install splat

``` r
# From GitHub
devtools::install_github("your-evitjohn/splat")

# From local source
devtools::install("path/to/splat")
```

If htslib is in a non-standard location:

``` bash
export HTSLIB_INCLUDE=$HOME/htslib/include
export HTSLIB_LIBS="$HOME/htslib/lib/libhts.a -lz -lbz2 -llzma -lcurl"
R CMD INSTALL splat/
```

## Quick start

### For a single cell

``` r
library(splat)

res <- process_bam_r("sample.bam", binsize = 500000L, mapq = 30L)
df  <- bam_to_df(res)
head(df)
```

### Batch processing - local parallel

``` r
bams <- list.files("GBMbams/", "\\.bam$", full.names = TRUE)

sp <- splat_processBam(
  bam_file_list = bams,
  genome        = "hg38",
  binsize       = 500000L,
  mapq          = 30L,
  max_isize     = 1000L,
  tn5_trim      = 10L,
  workers       = 8
)

sp
summary(sp)
```

### Batch processing - HPC cluster (LSF)

``` r
# Step 1: Generate submission script (login node)
splat_lsf_array(bams, outdir = "splat_run_01", genome = "hg38")
```

``` bash
# Step 2: Submit
bsub < splat_run_01/submit_splat.sh
```

``` r
# Step 3: Collect results
sp <- splat_collect("splat_run_01/rds/", genome = "hg38")
```

## Downstream

### QC filtering

``` r
sp_clean <- filter_cells(sp, min_reads = 50000)
```

### dplyr / ggplot2

``` r
tidy_df <- as_tidy(sp, cells = 1:10)

library(ggplot2)
ggplot(tidy_df, aes(start, read_counts)) +
  geom_point(size = 0.2, alpha = 0.4) +
  facet_grid(cell_id ~ chrom, scales = "free_x") +
  theme_minimal()
```

### Bioconductor

``` r
se <- as_summarized_experiment(sp)
SummarizedExperiment::assay(se, "reads")[1:5, 1:3]
```

### Subsetting

``` r
# By cell index
sp[, 1:10]

# By cell_id
sp[, c("Sample_SC560_cnv_1_R0C43", "Sample_SC560_cnv_1_R1C12")]

# By chromosome
sp[sp$bin_coords$chrom == "chr7", ]
```

## Package structure

```         
splat/
├── configure              # htslib detection (runs at install time)
├── DESCRIPTION
├── NAMESPACE
├── R/
│   ├── process_bam.R       # process_bam_r(), bam_to_df()  — single-cell
│   ├── splat_processBam.R  # splat_processBam()            — batch
│   ├── splat-class.R       # S3 class: new_splat, print, summary, [
│   ├── lsf.R              # splat_lsf_array(), splat_collect()
│   ├── coerce.R           # as_tidy(), as_summarized_experiment()
│   ├── utils.R            # filter_cells()
│   └── RcppExports.R      # auto-generated Rcpp binding
├── src/
│   ├── process_bam.h       # C++ header
│   ├── process_bam.cpp     # core htslib logic
│   ├── process_bam_rcpp.cpp  # Rcpp wrapper (opens BAM once per cell)
│   └── RcppExports.cpp     # auto-generated
└── README.md
```

## Workflow

```         
BAM files (1 per cell)
        │
        ▼
   splat_processBam()       ← local: mclapply(workers=N)
   ─── or ───
   splat_lsf_array()        ← HPC: generates bsub script
   splat_collect()           ← HPC: gathers per-cell RDS
        │
        ▼
   splat S3 object
   ├── reads        [bins × cells]
   ├── overlaps     [bins × cells]
   ├── max_overlaps [bins × cells]
   ├── mean_isize   [bins × cells]
   ├── bin_coords
   ├── cell_meta
   └── params
        │
        ├──► filter_cells()                   QC
        ├──► as_tidy()                        dplyr/ggplot2
        ├──► as_summarized_experiment()       Bioconductor
        └──► downstream SCCNO / segmentation
```
