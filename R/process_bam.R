#' @useDynLib splat, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# ---------------------------------------------------------------------------
# .build_chroms
#
# Internal helper. Builds the chromosome name vector for a given genome build.
# The genome-to-naming logic lives here in R (not in C++) so that adding
# support for a new organism requires only a one-line change, with no
# recompilation.
#
# Supported genomes:
#   hg38 / GRCh38  →  chr1 … chr22, chrX, chrY
#   hg19 / GRCh37  →  1 … 22, X, Y
#   hg18 / GRCh36  →  1 … 22, X, Y
# ---------------------------------------------------------------------------
.build_chroms <- function(genome) {
  autosomes <- as.character(1:22)
  sex       <- c("X", "Y")

  if (genome %in% c("hg38", "GRCh38")) {
    paste0("chr", c(autosomes, sex))
  } else if (genome %in% c("hg19", "GRCh37", "hg18", "GRCh36")) {
    c(autosomes, sex)
  } else {
    stop(
      "Unknown genome '", genome, "'. ",
      "Supported values: 'hg38'/'GRCh38' (chr-prefixed) or ",
      "'hg19'/'GRCh37'/'hg18'/'GRCh36' (no prefix).",
      call. = FALSE
    )
  }
}


#' Process a single BAM file and return binned statistics
#'
#' Wraps the C++ \code{process_bam_file()} routine. Fragments are:
#' \enumerate{
#'   \item Filtered by mapping quality (\code{mapq}) and insert size
#'         (\code{max_isize}).
#'   \item Trimmed by \code{tn5_trim} bp on each end to remove the
#'         Tn5 transposase footprint.
#'   \item Filtered by post-trim length (\code{min_fragment_length},
#'         \code{max_fragment_length}).
#'   \item Shadow-filtered: fragments sharing a start or end coordinate
#'         with a longer same-strand fragment are removed before both
#'         read-count and overlap-count computation.
#' }
#'
#' @param bam_file             Character. Path to the BAM file (`.bai` must exist).
#' @param genome               Character. Genome build. Controls chromosome
#'                             naming: \code{"hg38"}/\code{"GRCh38"} use
#'                             \code{chr}-prefixed names; \code{"hg19"}/
#'                             \code{"GRCh37"} use unprefixed names.
#'                             Default \code{"hg38"}.
#' @param binsize              Integer. Bin width in bp (default 1,000,000).
#' @param mapq                 Integer. Minimum mapping quality (default 30).
#' @param max_isize            Integer. Maximum raw insert size, bp, applied
#'                             before trimming (default 1000).
#' @param tn5_trim             Integer. Bp trimmed from each fragment end
#'                             (default 10).
#' @param min_fragment_length  Integer. Minimum post-trim fragment length, bp
#'                             (default 50). Fragments shorter than this after
#'                             trimming are discarded.
#' @param max_fragment_length  Integer. Maximum post-trim fragment length, bp
#'                             (default 600). Fragments longer than this are
#'                             likely chimeric ligation products and are
#'                             discarded.
#'
#' @return A named list, one element per chromosome found in the BAM.
#'   Each element contains: \code{bin_labels}, \code{read_counts},
#'   \code{overlaps}, \code{max_overlaps}, \code{mean_fragment_length},
#'   \code{t_eff}, \code{shadow_counts}, \code{chrlen}.
#'
#' @seealso [bam_to_df()], [splat_processBam()]
#' @export
process_bam_r <- function(bam_file,
                           genome              = "hg38",
                           binsize             = 1e6L,
                           mapq                = 30L,
                           max_isize           = 1000L,
                           tn5_trim            = 10L,
                           min_fragment_length = 50L,
                           max_fragment_length = 600L) {

  if (!file.exists(bam_file))
    stop("BAM file not found: ", bam_file)

  bai <- paste0(bam_file, ".bai")
  if (!file.exists(bai))
    stop("BAM index not found: ", bai,
         "\n  Run: samtools index ", bam_file)

  binsize             <- as.integer(binsize)
  mapq                <- as.integer(mapq)
  max_isize           <- as.integer(max_isize)
  tn5_trim            <- as.integer(tn5_trim)
  min_fragment_length <- as.integer(min_fragment_length)
  max_fragment_length <- as.integer(max_fragment_length)

  if (binsize < 1L)
    stop("binsize must be >= 1")
  if (mapq < 0L)
    stop("mapq must be >= 0")
  if (max_isize < 1L)
    stop("max_isize must be >= 1")
  if (tn5_trim < 0L)
    stop("tn5_trim must be >= 0")
  if (min_fragment_length < 1L)
    stop("min_fragment_length must be >= 1")
  if (max_fragment_length <= min_fragment_length)
    stop("max_fragment_length must be > min_fragment_length")

  chroms <- .build_chroms(genome)

  process_bam_file(bam_file, binsize, mapq, max_isize, tn5_trim,
                   min_fragment_length, max_fragment_length,
                   chroms)
}


#' Convert process_bam_r() output to a tidy data frame
#'
#' Columns returned:
#' \describe{
#'   \item{chrom}{Chromosome name.}
#'   \item{bin_label}{Bin coordinates label, e.g. \code{"1:1000000"}.}
#'   \item{start, end}{Bin start and end positions (1-based, closed).}
#'   \item{read_counts}{Shadow-adjusted fragment count per bin.}
#'   \item{overlaps}{Pairwise overlap count per bin (shadow-adjusted).}
#'   \item{max_overlaps}{Maximum simultaneous fragment depth per bin.}
#'   \item{mean_fragment_length}{E[t] per bin — arithmetic mean of
#'         post-trim, shadow-filtered fragment lengths.}
#'   \item{t_eff}{E[t²]/E[t] per bin — use this in the SPLAT overlap model,
#'         not \code{mean_fragment_length}. Equals mean for constant lengths;
#'         exceeds mean for variable (right-skewed) lengths.}
#'   \item{shadow_counts}{Number of shadow fragments removed per bin. Use
#'         as a QC metric: high values indicate library-prep artefacts.}
#'   \item{chrlen}{Chromosome length in bp.}
#' }
#'
#' @param bam_result Named list returned by [process_bam_r()].
#' @return A \code{data.frame} with one row per bin across all chromosomes,
#'   or \code{NULL} if \code{bam_result} is empty (no chromosomes passed
#'   filtering).
#' @export
bam_to_df <- function(bam_result) {

  if (length(bam_result) == 0L) return(NULL)

  rows <- lapply(names(bam_result), function(chrom) {
    x      <- bam_result[[chrom]]
    coords <- do.call(rbind, strsplit(x$bin_labels, ":", fixed = TRUE))

    data.frame(
      chrom                = chrom,
      bin_label            = x$bin_labels,
      start                = as.integer(coords[, 1]),
      end                  = as.integer(coords[, 2]),
      read_counts          = x$read_counts,
      overlaps             = x$overlaps,
      max_overlaps         = x$max_overlaps,
      mean_fragment_length = x$mean_fragment_length,
      t_eff                = x$t_eff,
      shadow_counts        = x$shadow_counts,
      chrlen               = x$chrlen,
      stringsAsFactors     = FALSE
    )
  })

  do.call(rbind, rows)
}
