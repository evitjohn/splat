# SPLAT — Development Reference

> **Purpose of this document:** Detailed technical reference for the `splat` R package. Attach this to a new chat session to provide full context on architecture, decisions made, current state, and next steps.

**GitHub repo:** https://github.com/evitjohn/splat
**Paper:** Weber, Tarabichi & Van Loo — "SPLAT: a method to improve copy number calling for tagmentation-based single-cell DNA sequencing" (in preparation)

---

## What SPLAT does

SPLAT is a method for copy number calling in tagmentation-based single-cell DNA sequencing (scDNA-seq). The key insight: in tagmentation-based protocols (no preamplification), fragments from *distinct* DNA copies can overlap, but fragments from the *same* copy cannot. This gives two complementary signals:

- **Read depth** `r_ℓ ~ Pois(λ · c_ℓ · D_ℓ)` — scales **linearly** with copy number
- **Pairwise overlaps** `h_ℓ ~ Pois(κ·D_ℓ + λ²·c_ℓ(c_ℓ-1)·D_ℓ·t_eff)` — scales **quadratically** with copy number

This breaks the scaling ambiguity (λ vs c) that plagues read-depth-only callers. Theorem 1 proves that for any segment with c_ℓ ≥ 2, the pair (read depth, overlaps) uniquely identifies both λ and c_ℓ.

Key parameters:
- `λ` — library efficiency (expected fragments per bp per haploid copy)
- `c_ℓ` — integer copy number in segment ℓ
- `κ` — background overlap rate (mapping artifacts, repeats)
- `t_eff = 2·E[T]` — effective overlap length from fragment-length distribution

---

## Pipeline steps (multi-step script)

```
Step 1:  Process BAM files          ← IMPLEMENTED (splat_processBam)
Step 2:  GC & mappability correction ← TODO
Step 3:  Depth normalisation         ← TODO
Step 4b: Dual-metric consensus CBS   ← TODO (read counts + overlap counts)
Step 5:  SCCNO (Poisson)             ← TODO
Step 5c: SCCNO (Negative Binomial)   ← TODO
```

---

## Package architecture (v0.1.0)

### Repository structure

```
splat/
├── configure              # htslib detection (runs at R CMD INSTALL time)
├── DESCRIPTION            # R >= 4.1.0, Imports: Rcpp, parallel
├── NAMESPACE
├── LICENSE                # MIT
├── .gitignore
├── README.md              # GitHub-facing (concise)
├── README_DEV.md          # This file (detailed)
├── R/
│   ├── RcppExports.R      # Auto-generated Rcpp binding
│   ├── process_bam.R      # process_bam_r(), bam_to_df() — single-cell wrappers
│   ├── splat_processBam.R # splat_processBam() — batch entry point
│   ├── splat-class.R      # S3 class: new_splat, print, summary, [, ncells, nbins, cell_ids
│   ├── lsf.R             # splat_lsf_array(), splat_collect() — HPC support
│   ├── coerce.R          # as_tidy(), as_summarized_experiment()
│   └── utils.R           # filter_cells()
├── src/
│   ├── process_bam.h      # C++ header: Insert, Event, ChromResult, function decls
│   ├── process_bam.cpp    # Core htslib logic: is_valid_read, get_stats, overlap counting
│   ├── process_bam_rcpp.cpp  # Rcpp [[export]]: process_bam_file() — opens BAM once
│   ├── RcppExports.cpp    # Auto-generated
│   └── Makevars.in        # Template (configure fills in PKG_CPPFLAGS/PKG_LIBS)
└── src/Makevars           # .gitignored — machine-specific, auto-generated
```

### C++ layer details

**`process_bam.cpp`** — core logic:
- `is_valid_read()`: filters on MAPQ, duplicates, read1-only, same-chromosome pairs, insert size
- `get_stats()`: for one chromosome given an open BAM handle — bins fragments, applies Tn5 trimming, computes overlap counts via sweep-line algorithm
- `compute_insert_stats()`: sweep-line over sorted start/end events, counts pairwise overlaps and max simultaneous depth
- Tn5 trimming: trims `tn5_trim` bp from each fragment end, skips fragments < 50bp after trimming

**`process_bam_rcpp.cpp`** — Rcpp wrapper:
- `process_bam_file()`: opens BAM/index/header **once**, loops chr1-22+chrX+chrY calling `get_stats()`, closes once. Returns named R list.
- **Key optimization over original code:** the original `processBam` package opened and closed the BAM 24 times per cell (once per chromosome). This version opens once.

**Build system:**
- `configure` script detects htslib via: (1) pkg-config, (2) HTSLIB_INCLUDE/HTSLIB_LIBS env vars, (3) common prefix paths, (4) Rhtslib fallback
- Generates `src/Makevars` with correct flags
- **No Fortran libraries** — PKG_LIBS is just htslib, no $(FLIBS)

### R layer details

**`process_bam.R`** — single-cell wrappers:
- `process_bam_r(bam_file, binsize, mapq, max_isize, tn5_trim)` → named list per chromosome
- `bam_to_df(bam_result)` → tidy data.frame with columns: `chrom`, `bin_label`, `start`, `end`, `read_counts`, `overlaps`, `max_overlaps`, `mean_isize`, `chrlen`

**`splat_processBam.R`** — batch entry point:
- `splat_processBam(bam_file_list, genome, binsize, mapq, max_isize, tn5_trim, workers)`
- Parallelism via `parallel::mclapply()` (fork-based, zero extra deps)
- Error handling: each cell wrapped in `tryCatch`, failed cells dropped with warnings
- Cell ID derived from BAM filename sans `.bam`
- Returns S3 `splat` object

**`splat-class.R`** — S3 class:
- `new_splat(reads, overlaps, max_overlaps, mean_isize, bin_coords, cell_meta, params)` with validation
- `print.splat`, `summary.splat` — shows cell/bin counts, read/overlap distributions
- `[.splat` — subset by bins (rows) and cells (columns, by index or cell_id character)
- Generics: `ncells()`, `nbins()`, `cell_ids()`

**`lsf.R`** — HPC:
- `splat_lsf_array()` writes bam_manifest.txt + run_one_cell.R + submit_splat.sh (bsub job array)
- `splat_collect()` reads per-cell RDS files from completed job array → `splat` object

**`coerce.R`** — downstream:
- `as_tidy()` → long data.frame (one row per bin × cell), optional cell_meta merge
- `as_summarized_experiment()` → RangedSummarizedExperiment with 4 assays

### The `splat` S3 object

```
splat object
├── reads        numeric matrix [6188 bins × N cells]  — fragment counts
├── overlaps     numeric matrix [6188 bins × N cells]  — pairwise overlap counts
├── max_overlaps numeric matrix [6188 bins × N cells]  — peak overlap depth
├── mean_isize   numeric matrix [6188 bins × N cells]  — mean insert size per bin
├── bin_coords   data.frame [6188 rows]
│   ├── chrom    chr1..chr22, chrX, chrY
│   ├── start    1-based
│   ├── end      
│   └── chrlen   chromosome length from BAM header
├── cell_meta    data.frame [N rows]
│   ├── cell_id       filename sans .bam
│   ├── bam_path      full path
│   ├── n_reads       total reads
│   ├── n_overlaps    total overlaps
│   └── median_isize  median of per-bin mean insert sizes
└── params       list
    ├── genome, binsize, mapq, max_isize, tn5_trim
    ├── workers, n_input, n_failed
    └── timestamp
```

Default bins for hg38 at 500kb: **6,188 bins** across chr1-22 + chrX + chrY.

---

## Key design decisions

1. **mclapply over OpenMP**: BAM processing is I/O-bound. Apple Clang doesn't ship OpenMP, and the fork-based `mclapply` is zero-dependency, works on macOS + Linux. Each forked worker gets its own htslib handles.

2. **Failed cells dropped, not kept as NA**: Simplifies downstream matrix operations. Failures logged as warnings. `cell_meta` only contains passing cells.

3. **All four signal matrices stored**: `reads`, `overlaps`, `max_overlaps`, `mean_isize`. Even though SCCNO primarily uses reads + overlaps, max_overlaps is useful for QC and mean_isize feeds into `t_eff` estimation.

4. **No saving by default**: `splat_processBam()` returns the object in memory. User calls `saveRDS()` if they want persistence.

5. **configure script for portability**: Detects htslib via 4 fallback paths. Important because users may have Homebrew, conda, system packages, or manual installs.

---

## Build & development notes

### Development workflow

```r
devtools::load_all("path/to/splat/")  # compile + load without installing
devtools::clean_dll("path/to/splat/") # force recompile of C++
```

### Known environment issue (resolved)

If R is x86_64 (e.g., R 4.1.0 on Apple Silicon) but Homebrew htslib is arm64, you get `symbol not found '_bam_destroy1'`. Fix: use native arm64 R (4.5+) or build x86_64 htslib from source.

### Testing

Tested on:
- macOS (M4 Max), R 4.5.2, arm64 R, Homebrew htslib 1.23
- 7 GBM scDNA-seq BAM files → 7 cells × 6,188 bins in 2.6s

---

## Next steps (TODO)

### Step 2: GC & mappability correction
- Per-bin GC content from reference genome (existing `correct_gc.R` and `gc_content.R` from old processBam branch)
- Lowess/loess correction of read counts against GC
- Mappability blacklist filtering (ENCODE/UCSC blacklists)

### Step 3: Depth normalisation
- Per-cell normalisation (total counts, median, etc.)
- Cross-cell normalisation for batch effects

### Step 4: Segmentation
- Dual-metric consensus CBS using both read counts and overlap counts
- Or fused lasso approach from the paper (k-NN fused lasso, Problem 2/3)

### Step 5: SCCNO inference
- **Poisson model** (Problem 1): coordinate ascent over λ and c, grid search λ init
- **Negative binomial model**: adds dispersion φ for overdispersion
- Lambda initialisation from autosomal mode (§3.1.1 of updated methods)
- Kappa estimation from CN=1/0/2 segments (§3.1.2)
- Anchored thresholds for early iterations (§3.1.3)
- Bayesian prior on lambda (§3.1.4)

### Beyond single-cell
- **Problem 2 (JCNCC)**: joint copy number calling + clustering via k-NN fused lasso + α-expansion graph cuts
- **Problem 3 (SCCNCCS)**: adds joint segmentation with within-cell + between-cell TV penalties

---

## Reference documents

- `Splat_20260127.pdf` — original paper/preprint with theory, Theorem 1 proof, Problems 1-3
- `SPLAT_Problem1_SCCNO-2.Rmd` — updated methods document with:
  - Random fragment-length overlap derivation (t_eff = 2·E[T])
  - Background overlap rate κ
  - Negative binomial extension
  - Full SCCNO algorithm (§3.1.1–3.1.6): lambda init, kappa estimation, anchored CN assignment, Bayesian lambda update, dispersion estimation
