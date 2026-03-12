################################################################################
# build_gc_references.R
#
# Run ONCE by the package developer to generate the pre-computed reference
# files bundled in splat/inst/extdata/.
#
# Generates one .rds per genome/binsize combination containing:
#   chrom, start, end, gc_content, mappability, is_blacklist, n_content
#
# Requirements (install before running):
#   BiocManager::install(c("BSgenome.Hsapiens.UCSC.hg38",
#                          "BSgenome.Hsapiens.UCSC.hg19",
#                          "GenomicRanges", "rtracklayer", "Biostrings"))
#   install.packages("data.table")  # for robust bedGraph parsing
#
# External files needed (downloaded below or provided manually):
#   - Umap 100bp mappability bedgraph.gz for hg38 and hg19 (bismap.hoffmanlab.org)
#   - ENCODE blacklist v2 bed.gz files for hg38 and hg19 (Boyle Lab GitHub)
################################################################################

suppressPackageStartupMessages({
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(BSgenome.Hsapiens.UCSC.hg19)
  library(GenomicRanges)
  library(rtracklayer)
  library(Biostrings)
})

# ==============================================================================
# Configuration
# ==============================================================================

BUILDS <- c("hg19")

# Fixed bin sizes in base pairs
BINSIZES <- c(
  "1000kb" = 1000000L,
  "500kb"  =  500000L,
  "250kb"  =  250000L,
  "100kb"  =  100000L
)

# Canonical autosomes + sex chromosomes (UCSC naming)
CHROMS_HG38 <- paste0("chr", c(1:22, "X", "Y"))
CHROMS_HG19 <- paste0("chr", c(1:22, "X", "Y"))

# Output directory (package inst/extdata)
OUT_DIR <- file.path("splat/data-raw/inst/", "extdata")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# External reference file paths -- set by download_references(), do not edit
# Format: Umap k100 bedgraph (4-col: chrom start end score)
# Source: https://bismap.hoffmanlab.org
MAPPABILITY_FILES <- list(
  hg38 = "refs/hg38.k100.umap.bedgraph.gz",
  hg19 = "refs/hg19.k100.umap.bedgraph.gz"
)

BLACKLIST_FILES <- list(
  hg38 = "refs/hg38-blacklist.v2.bed.gz",
  hg19 = "refs/hg19-blacklist.v2.bed.gz"
)

# ==============================================================================
# Download reference files (skip if already present)
# ==============================================================================

download_references <- function() {
  dir.create("refs", showWarnings = FALSE)

  # Umap 100bp mappability -- hg38
  # Available formats at https://bismap.hoffmanlab.org/raw/hg38/:
  #   k100.umap.bedgraph.gz  (used here -- 4-col bedGraph, rtracklayer-compatible)
  #   k100.umap.bed.gz       (BED format, single-read mappability)
  #   k100.umap.bb           (bigBed)
  #   k100.umap.wg.gz        (WIG format)
  if (!file.exists(MAPPABILITY_FILES$hg38)) {
    message("Downloading Umap hg38 100bp mappability bedgraph (~500 MB)...")
    download.file(
      url      = "https://bismap.hoffmanlab.org/raw/hg38/k100.umap.bedgraph.gz",
      destfile = MAPPABILITY_FILES$hg38,
      mode     = "wb"
    )
  }

  # Umap 100bp mappability -- hg19
  if (!file.exists(MAPPABILITY_FILES$hg19)) {
    message("Downloading Umap hg19 100bp mappability bedgraph (~500 MB)...")
    download.file(
      url      = "https://bismap.hoffmanlab.org/raw/hg19/k100.umap.bedgraph.gz",
      destfile = MAPPABILITY_FILES$hg19,
      mode     = "wb"
    )
  }

  # ENCODE blacklist v2 -- keep as .bed.gz, rtracklayer reads gzipped BED natively
  if (!file.exists(BLACKLIST_FILES$hg38)) {
    message("Downloading ENCODE blacklist v2 hg38...")
    download.file(
      url      = paste0("https://github.com/Boyle-Lab/Blacklist/raw/master/",
                        "lists/hg38-blacklist.v2.bed.gz"),
      destfile = BLACKLIST_FILES$hg38,
      mode     = "wb"
    )
  }

  if (!file.exists(BLACKLIST_FILES$hg19)) {
    message("Downloading ENCODE blacklist v2 hg19...")
    download.file(
      url      = paste0("https://github.com/Boyle-Lab/Blacklist/raw/master/",
                        "lists/hg19-blacklist.v2.bed.gz"),
      destfile = BLACKLIST_FILES$hg19,
      mode     = "wb"
    )
  }
}

# ==============================================================================
# Core helper: build fixed bins for one genome build
# ==============================================================================

make_bins_gr <- function(bsgenome, chroms, binsize) {
  # Get chromosome lengths for selected chromosomes
  si   <- seqinfo(bsgenome)
  lens <- seqlengths(si)[chroms]

  # Build all bins in one shot: expand starts/ends/chroms in parallel,
  # then construct a single GRanges. This avoids tileGenome (returns
  # GRangesList, unlist blocked in newer Bioconductor) and avoids
  # do.call(c, list_of_GRanges) which can return a list instead of GRanges.
  starts_list <- mapply(
    function(chrom_len) seq(1L, chrom_len, by = binsize),
    lens,
    SIMPLIFY = FALSE
  )
  ends_list <- mapply(
    function(chrom_len) pmin(seq(1L, chrom_len, by = binsize) + binsize - 1L,
                              chrom_len),
    lens,
    SIMPLIFY = FALSE
  )

  all_starts  <- unlist(starts_list,  use.names = FALSE)
  all_ends    <- unlist(ends_list,    use.names = FALSE)
  all_chroms  <- rep(chroms, times = lengths(starts_list))

  bins <- GRanges(
    seqnames = all_chroms,
    ranges   = IRanges(start = all_starts, end = all_ends),
    seqinfo  = si[chroms]
  )
  bins
}

# ==============================================================================
# GC content computation
# ==============================================================================

compute_gc <- function(bins_gr, bsgenome) {
  message("  Computing GC content for ", length(bins_gr), " bins...")
  seqs  <- getSeq(bsgenome, bins_gr)

  # G+C fraction (excluding N bases)
  gc_counts <- letterFrequency(seqs, letters = "GC")
  at_counts  <- letterFrequency(seqs, letters = "AT")
  n_counts   <- letterFrequency(seqs, letters = "N")

  valid_bases <- gc_counts + at_counts  # excludes N
  gc_frac     <- ifelse(valid_bases > 0, gc_counts / valid_bases, NA_real_)
  n_frac      <- n_counts / width(bins_gr)

  list(gc_content = as.numeric(gc_frac),
       n_content  = as.numeric(n_frac))
}

# ==============================================================================
# Mappability computation
# ==============================================================================

compute_mappability <- function(bins_gr, bedgraph_path) {
  message("  Computing mappability from: ", basename(bedgraph_path),
          " (importing full file, this may take a minute...)")

  # rtracklayer::import() fails on some Umap bedGraph files where adjacent
  # lines are concatenated without a newline (e.g. "211624chr3"). Parse with
  # data.table::fread() via a pipe through gunzip which handles this correctly.
  #
  # bedGraph format: chrom  start  end  score  (0-based half-open coords)
  # We convert start to 1-based by adding 1 to match Bioconductor convention.

  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required for mappability import.\n",
         "Install it with: install.packages('data.table')")
  }

  map_dt <- data.table::fread(
    cmd         = paste("gunzip -c", shQuote(bedgraph_path)),
    header      = FALSE,
    sep         = "\t",
    col.names   = c("chrom", "start", "end", "score"),
    colClasses  = c("character", "integer", "integer", "numeric"),
    showProgress = FALSE
  )

  # Drop any lines that failed to parse cleanly (NA in numeric columns)
  map_dt <- map_dt[!is.na(map_dt$score) & !is.na(map_dt$start), ]

  # Convert from 0-based half-open (bedGraph) to 1-based closed (Bioconductor)
  map_gr <- GRanges(
    seqnames = map_dt$chrom,
    ranges   = IRanges(start = map_dt$start + 1L, end = map_dt$end),
    score    = map_dt$score
  )
  rm(map_dt)

  # Restrict to chromosomes present in BOTH our bins AND the bedGraph
  # (chrY and other chromosomes may be absent from the mappability file)
  target_chroms  <- unique(as.character(seqnames(bins_gr)))
  present_chroms <- intersect(target_chroms, seqlevels(map_gr))
  map_gr         <- keepSeqlevels(map_gr, present_chroms, pruning.mode = "coarse")

  missing_chroms <- setdiff(target_chroms, present_chroms)
  if (length(missing_chroms) > 0) {
    message("  Note: ", length(missing_chroms),
            " chromosome(s) absent from mappability file -- set to 0: ",
            paste(missing_chroms, collapse = ", "))
  }

  # For each bin, compute mean mappability weighted by overlap length
  hits        <- findOverlaps(bins_gr, map_gr, ignore.strand = TRUE)
  query_idx   <- queryHits(hits)
  subject_idx <- subjectHits(hits)

  overlap_w <- width(pintersect(
    bins_gr[query_idx],
    map_gr[subject_idx],
    ignore.strand = TRUE
  ))

  map_scores     <- map_gr$score[subject_idx]
  weighted       <- tapply(map_scores * overlap_w, query_idx, sum, simplify = TRUE)
  bin_widths_hit <- tapply(overlap_w,              query_idx, sum, simplify = TRUE)

  # Initialise output: bins with no bedGraph overlap are fully unmappable -> 0
  mappability           <- rep(0, length(bins_gr))
  hit_bins              <- as.integer(names(weighted))
  mappability[hit_bins] <- as.numeric(weighted) / as.numeric(bin_widths_hit)

  mappability
}

# ==============================================================================
# Blacklist computation
# ==============================================================================

compute_blacklist <- function(bins_gr, blacklist_path) {
  message("  Computing blacklist overlap from: ", basename(blacklist_path))

  bl_gr <- import(blacklist_path, format = "bed")
  bl_gr <- keepSeqlevels(bl_gr,
                          intersect(seqlevels(bl_gr), seqlevels(bins_gr)),
                          pruning.mode = "coarse")

  # Fraction of each bin overlapping a blacklisted region
  hits      <- findOverlaps(bins_gr, bl_gr, ignore.strand = TRUE)
  query_idx <- queryHits(hits)

  overlap_w <- width(pintersect(
    bins_gr[query_idx],
    bl_gr[subjectHits(hits)],
    ignore.strand = TRUE
  ))

  bl_frac <- rep(0, length(bins_gr))
  if (length(query_idx) > 0) {
    bl_per_bin       <- tapply(overlap_w, query_idx, sum, simplify = TRUE)
    hit_bins         <- as.integer(names(bl_per_bin))
    bl_frac[hit_bins] <- as.numeric(bl_per_bin) / width(bins_gr[hit_bins])
  }

  # Logical flag: bin is blacklisted if > 50% of its length overlaps blacklist
  bl_frac > 0.5
}

# ==============================================================================
# Absolute genomic position (abspos)
# ==============================================================================

# Compute cumulative absolute position for each bin's start coordinate.
# Chromosomes are concatenated in the standard order (chr1, chr2, ..., chrY)
# with a 1 bp gap between them (matching CopyKit convention).
# abspos of a bin = sum of all preceding chromosome lengths + bin start.
compute_abspos <- function(ref, bsgenome, chroms) {
  si   <- seqinfo(bsgenome)
  lens <- seqlengths(si)[chroms]

  # Cumulative offset: chr1 starts at 0, chr2 starts at len(chr1)+1, etc.
  offsets        <- c(0, cumsum(as.numeric(lens[-length(lens)]) + 1L))
  names(offsets) <- chroms

  ref$abspos <- offsets[ref$chrom] + ref$start
  ref
}

# ==============================================================================
# Chromosome arm assignment (arm)
# ==============================================================================

# Download cytoBand.txt.gz from UCSC and extract centromere boundaries
# (rows with gieStain == "acen"), then assign each bin to "p" or "q" arm.
# Bins overlapping the centromere itself are labelled "cen".
get_centromeres <- function(build) {
  url <- sprintf(
    "http://hgdownload.soe.ucsc.edu/goldenPath/%s/database/cytoBand.txt.gz",
    build
  )

  dest <- file.path("refs", sprintf("%s_cytoBand.txt.gz", build))
  if (!file.exists(dest)) {
    message("  Downloading cytoBand for ", build, "...")
    download.file(url, destfile = dest, mode = "wb", quiet = TRUE)
  }

  cyto <- read.table(dest, sep = "\t", header = FALSE,
                     col.names = c("chrom", "start", "end", "name", "gieStain"),
                     stringsAsFactors = FALSE)

  # acen rows = centromeric bands (two per chromosome: p11.1 and q11)
  cen <- cyto[cyto$gieStain == "acen", ]

  # Collapse to one row per chromosome: min(start) to max(end)
  cen_bounds <- do.call(rbind, lapply(split(cen, cen$chrom), function(x) {
    data.frame(chrom     = x$chrom[1],
               cen_start = min(x$start) + 1L,  # convert to 1-based
               cen_end   = max(x$end),
               stringsAsFactors = FALSE)
  }))

  cen_bounds
}

compute_arm <- function(ref, build) {
  message("  Assigning chromosome arms from cytoBand...")
  cen <- get_centromeres(build)

  # Default: all bins start as NA
  arm <- rep(NA_character_, nrow(ref))

  for (i in seq_len(nrow(cen))) {
    chr       <- cen$chrom[i]
    cen_start <- cen$cen_start[i]
    cen_end   <- cen$cen_end[i]

    idx <- which(ref$chrom == chr)
    if (length(idx) == 0) next

    bin_start <- ref$start[idx]
    bin_end   <- ref$end[idx]

    # p arm: bin ends before centromere starts
    arm[idx[bin_end   <  cen_start]] <- "p"
    # q arm: bin starts after centromere ends
    arm[idx[bin_start >  cen_end  ]] <- "q"
    # centromere: bin overlaps centromere region
    arm[idx[bin_start <= cen_end & bin_end >= cen_start]] <- "cen"
  }

  # Chromosomes not in cytoBand (shouldn't happen for standard chroms)
  # leave as NA -- will be visible in the output
  n_na <- sum(is.na(arm))
  if (n_na > 0) {
    warning("  ", n_na, " bins could not be assigned an arm (NA)")
  }

  ref$arm <- arm
  ref
}

# ==============================================================================
# Main build loop
# ==============================================================================

build_reference <- function(build, binsize_bp, binsize_name) {

  message("\n=== Building: ", build, " / ", binsize_name, " ===")

  # Select BSgenome and chromosomes
  if (build == "hg38") {
    bsgenome <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38
    chroms   <- CHROMS_HG38
  } else {
    bsgenome <- BSgenome.Hsapiens.UCSC.hg19::BSgenome.Hsapiens.UCSC.hg19
    chroms   <- CHROMS_HG19
  }

  # Build bin GRanges
  bins_gr <- make_bins_gr(bsgenome, chroms, binsize_bp)
  message("  Total bins: ", length(bins_gr))

  # Compute each annotation
  gc_res       <- compute_gc(bins_gr, bsgenome)
  mappability  <- compute_mappability(bins_gr, MAPPABILITY_FILES[[build]])
  is_blacklist <- compute_blacklist(bins_gr, BLACKLIST_FILES[[build]])

  # Assemble output data.frame
  ref <- data.frame(
    chrom        = as.character(seqnames(bins_gr)),
    start        = start(bins_gr),
    end          = end(bins_gr),
    gc_content   = round(gc_res$gc_content, 4),
    n_content    = round(gc_res$n_content,  4),
    mappability  = round(mappability, 4),
    is_blacklist = is_blacklist,
    stringsAsFactors = FALSE
  )

  # Natural chromosome sort: chr1, chr2, ..., chr10, ..., chrX, chrY
  chrom_order <- paste0("chr", c(1:22, "X", "Y"))
  ref$chrom   <- factor(ref$chrom, levels = chrom_order)
  ref         <- ref[order(ref$chrom, ref$start), ]
  ref$chrom   <- as.character(ref$chrom)

  # Add abspos and arm (computed after sorting so chromosome order is stable)
  ref <- compute_abspos(ref, bsgenome, chroms)
  ref <- compute_arm(ref, build)

  # Save
  out_file <- file.path(OUT_DIR,
                         sprintf("%s_%s_gc_map.rds", build, binsize_name))
  saveRDS(ref, file = out_file, compress = "xz")

  message("  Saved: ", out_file,
          " (", nrow(ref), " bins, ",
          round(file.size(out_file) / 1024), " KB)")

  invisible(ref)
}

# ==============================================================================
# Run
# ==============================================================================

download_references()

for (build in BUILDS) {
  for (nm in names(BINSIZES)) {
    build_reference(build, BINSIZES[[nm]], nm)
  }
}

message("\nAll reference files written to: ", OUT_DIR)
message("Add these to your package with: usethis::use_data_raw()")

# ==============================================================================
# Move files
# ==============================================================================
source_folder      <- "splat/data-raw/inst/extdata"
destination_folder <- "splat/inst/extdata/"
dir.create(destination_folder, showWarnings = F, recursive = T)

files_to_move     <- list.files(source_folder, full.names = TRUE)
destination_files <- file.path(destination_folder, basename(files_to_move))
success           <- file.rename(from = files_to_move, to = destination_files)

# Check
if (all(success)) {
  message("All ", sum(success), " files moved successfully")
} else {
  warning("Failed to move: ", 
          paste(basename(files_to_move[!success]), collapse = ", "),
          "\nTry file.copy() + file.remove() instead")
}

# Verify destination
list.files(destination_folder)

# Remove raw folder
unlink("processBam/data-raw/inst", recursive = TRUE)