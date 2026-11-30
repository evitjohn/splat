################################################################################
# R/gc_content.R
#
# Internal functions for loading GC/mappability/blacklist references
# and annotating splat bin_coords.
################################################################################

# Infer binsize label (500000 -> "500kb")
.binsize_label <- function(binsize) {
  kb <- binsize / 1000L
  if (kb >= 1000L) {
    sprintf("%dkb", as.integer(kb))
  } else {
    sprintf("%dkb", as.integer(kb))
  }
}

# Load pre-computed reference .rds from inst/extdata/
.load_reference <- function(genome, binsize) {
  label    <- .binsize_label(binsize)
  filename <- sprintf("%s_%s_gc_map.rds", genome, label)
  path     <- system.file("extdata", filename, package = "splat")

  if (!nzchar(path) || !file.exists(path)) {
    return(NULL)
  }

  message("Loading pre-computed GC reference: ", filename)
  readRDS(path)
}


# Annotate bin_coords from a pre-computed reference using match() on chrom+start
.annotate_from_reference <- function(bin_coords, ref,
                                      mappability_cutoff,
                                      use_blacklist,
                                      high_n_cutoff) {

  # Build lookup key
  # chromosome names are matched with the chr prefix whatever the BAM used (hg19 BAMs are unprefixed)
  key_bc  <- paste(.chrom_norm(bin_coords$chrom),
                   as.integer(bin_coords$start), sep = "_")
  key_ref <- paste(.chrom_norm(ref$chrom),
                   as.integer(ref$start), sep = "_")

  idx <- match(key_bc, key_ref)

  bin_coords$gc_content   <- ref$gc_content[idx]
  bin_coords$n_content    <- ref$n_content[idx]
  bin_coords$mappability  <- ref$mappability[idx]
  bin_coords$is_blacklist <- ref$is_blacklist[idx]

  if ("abspos" %in% names(ref)) bin_coords$abspos <- ref$abspos[idx]
  if ("arm"    %in% names(ref)) bin_coords$arm    <- ref$arm[idx]

  # Warn if many bins unmatched
 n_unmatched <- sum(is.na(idx))
  if (n_unmatched > 0) {
    pct <- n_unmatched / nrow(bin_coords) * 100
    if (pct > 5) {
      warning(n_unmatched, " bin(s) (", round(pct, 1),
              "%) had no match in reference. Check genome/binsize.",
              call. = FALSE)
    } else {
      message(n_unmatched, " bin(s) (", round(pct, 1),
              "%) not in reference (centromeric/heterochromatic) - use_bin=FALSE.")
    }
  }

  # Compute use_bin
  bin_coords$use_bin <- .compute_use_bin(
    mappability        = bin_coords$mappability,
    is_blacklist       = bin_coords$is_blacklist,
    n_content          = bin_coords$n_content,
    gc_content         = bin_coords$gc_content,
    mappability_cutoff = mappability_cutoff,
    use_blacklist      = use_blacklist,
    high_n_cutoff      = high_n_cutoff
  )

  bin_coords
}


# BSgenome fallback: compute GC on the fly (no mappability/blacklist)
.annotate_from_bsgenome <- function(bin_coords, genome, high_n_cutoff) {

  pkg <- switch(genome,
    hg38 = "BSgenome.Hsapiens.UCSC.hg38",
    hg19 = "BSgenome.Hsapiens.UCSC.hg19"
  )

  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' is required for custom bin sizes.\n",
         "Install: BiocManager::install('", pkg, "')")
  }

  bsgenome <- get(pkg, envir = asNamespace(pkg))

  if (!requireNamespace("GenomicRanges", quietly = TRUE) ||
      !requireNamespace("Biostrings",    quietly = TRUE)) {
    stop("Packages 'GenomicRanges' and 'Biostrings' are required.\n",
         "Install: BiocManager::install(c('GenomicRanges','Biostrings'))")
  }

  bins_gr <- GenomicRanges::GRanges(
    seqnames = bin_coords$chrom,
    ranges   = IRanges::IRanges(start = bin_coords$start, end = bin_coords$end)
  )

  message("Computing GC content for ", length(bins_gr),
          " bins from BSgenome (may take ~30-60s)...")

  seqs      <- BSgenome::getSeq(bsgenome, bins_gr)
  gc_counts <- Biostrings::letterFrequency(seqs, letters = "GC")
  at_counts <- Biostrings::letterFrequency(seqs, letters = "AT")
  n_counts  <- Biostrings::letterFrequency(seqs, letters = "N")

  valid_bases <- gc_counts + at_counts
  bin_coords$gc_content  <- ifelse(valid_bases > 0,
                                    round(gc_counts / valid_bases, 4),
                                    NA_real_)
  bin_coords$n_content   <- round(n_counts / (gc_counts + at_counts + n_counts), 4)
  bin_coords$mappability  <- NA_real_
  bin_coords$is_blacklist <- NA
  bin_coords$abspos       <- NA_real_
  bin_coords$arm          <- NA_character_

  bin_coords$use_bin <- !is.na(bin_coords$gc_content) &
                        (is.na(bin_coords$n_content) |
                         bin_coords$n_content <= high_n_cutoff)

  bin_coords
}


# Compute use_bin logical flag
.compute_use_bin <- function(mappability, is_blacklist, n_content, gc_content,
                              mappability_cutoff, use_blacklist, high_n_cutoff) {
  use <- rep(TRUE, length(gc_content))
  use[is.na(gc_content)] <- FALSE
  use[!is.na(n_content) & n_content > high_n_cutoff] <- FALSE
  use[!is.na(mappability) & mappability < mappability_cutoff] <- FALSE
  if (use_blacklist) {
    use[!is.na(is_blacklist) & is_blacklist] <- FALSE
  }
  use
}
