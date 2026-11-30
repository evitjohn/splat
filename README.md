# splat

**Absolute copy number and DNA content of single cells from tagmentation-based single-cell DNA sequencing.**

splat is an R package that calls integer copy number and total DNA content for every cell in an
amplification-free, tagmentation-based single-cell whole-genome sequencing experiment.

## The problem

Read depth alone gives the *relative* copy number of a cell: a diploid genome and the same genome doubled
produce the same read-depth profile. Existing callers choose between such solutions with a ploidy prior or a
preference for the lowest ploidy that fits. splat is designed to make that choice from the data of each cell, so
that cells before and after whole-genome doubling, and cells in different phases of the cell cycle, can be told
apart.

## What it does

- counts sequencing fragments per genomic bin for each cell, directly from BAM files
- corrects for GC content and mappability and masks unreliable regions
- segments each cell's genome
- calls integer copy number per segment and total DNA content per cell
- groups cells into subclones and plots copy-number heatmaps and single-cell profiles
- reports per-cell quality measures

## Input

- one coordinate-sorted, paired-end BAM file per cell
- libraries prepared by tagmentation without whole-genome amplification (for example ACT, DLP+, DNTR-seq)
- human genome builds hg38 or hg19

## Output

- a bins × cells matrix of integer copy number
- a per-cell table with DNA content, subclone and quality measures
- per-cell segment tables and per-subclone consensus profiles

## Status

splat is under active development and is not yet released. The code, documentation and benchmarks will be made
available here with the accompanying publication.

## Authors

Evit John, Leah L. Weber, Maxime Tarabichi, Peter Van Loo

## Contact

Evit John, The University of Texas MD Anderson Cancer Center — erjohn@mdanderson.org

## Citation

SPLAT. *In preparation.*

MIT license.
