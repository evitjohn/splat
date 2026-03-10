#' Collect per-cell CSV files into a splat object
#'
#' Reads CSV files produced by the Snakemake workflow (or any per-cell
#' processing that writes `bam_to_df()`-format CSVs) and assembles a
#' [splat] object. Failed or malformed files are dropped with warnings.
#'
#' Each CSV must have columns: `chrom`, `bin_label`, `start`, `end`,
#' `read_counts`, `overlaps`, `max_overlaps`, `mean_isize`, `chrlen`.
#' This matches the output of [bam_to_df()].
#'
#' @param csv_dir  Character. Directory containing `.csv` files (one per cell).
#' @param genome   Character. Genome label (default `"hg38"`).
#' @param binsize  Integer. Bin size used during processing (default 500000).
#' @param mapq     Integer. MAPQ used during processing (default 30).
#' @param max_isize Integer. Max insert size used (default 1000).
#' @param tn5_trim  Integer. Tn5 trim used (default 10).
#'
#' @return A [splat] object.
#'
#' @examples
#' \dontrun{
#' # After Snakemake finishes:
#' sp <- splat_collect("csv/", genome = "hg38")
#' summary(sp)
#' }
#'
#' @export
splat_collect <- function(csv_dir,
                          genome    = "hg38",
                          binsize   = 500000L,
                          mapq      = 30L,
                          max_isize = 1000L,
                          tn5_trim  = 10L) {

  csv_files <- list.files(csv_dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(csv_files) == 0L) stop("No .csv files found in: ", csv_dir)

  message(sprintf("splat_collect: reading %d CSV files...", length(csv_files)))

  # ---- read all CSVs --------------------------------------------------------
  required_cols <- c("chrom", "start", "end", "read_counts",
                     "overlaps", "max_overlaps", "mean_isize", "chrlen")

  results <- lapply(csv_files, function(f) {
    cell_id <- tools::file_path_sans_ext(basename(f))
    tryCatch({
      df <- read.csv(f, stringsAsFactors = FALSE)

      # validate columns
      missing_cols <- setdiff(required_cols, names(df))
      if (length(missing_cols) > 0L) {
        stop("missing columns: ", paste(missing_cols, collapse = ", "))
      }

      list(cell_id = cell_id, status = "ok", df = df, error = NA_character_)
    }, error = function(e) {
      list(cell_id = cell_id, status = "failed", df = NULL,
           error = conditionMessage(e))
    })
  })

  # ---- separate ok / failed -------------------------------------------------
  statuses <- vapply(results, `[[`, character(1), "status")
  ok_idx   <- which(statuses == "ok")
  fail_idx <- which(statuses == "failed")

  for (fi in fail_idx) {
    warning(sprintf("Cell '%s' failed: %s",
                    results[[fi]]$cell_id, results[[fi]]$error),
            call. = FALSE)
  }
  if (length(ok_idx) == 0L) stop("All cells failed.")

  message(sprintf("splat_collect: %d passed, %d failed",
                  length(ok_idx), length(fail_idx)))

  # ---- build bin_coords from first successful cell --------------------------
  ref_df <- results[[ok_idx[1]]]$df
  bin_coords <- data.frame(
    chrom  = ref_df$chrom,
    start  = ref_df$start,
    end    = ref_df$end,
    chrlen = ref_df$chrlen,
    stringsAsFactors = FALSE
  )
  nbins <- nrow(bin_coords)

  # ---- assemble matrices ----------------------------------------------------
  ncells_ok <- length(ok_idx)

  reads_mat    <- matrix(NA_real_, nbins, ncells_ok)
  overlaps_mat <- matrix(NA_real_, nbins, ncells_ok)
  maxov_mat    <- matrix(NA_real_, nbins, ncells_ok)
  isize_mat    <- matrix(NA_real_, nbins, ncells_ok)

  cids        <- character(ncells_ok)
  n_reads_v   <- numeric(ncells_ok)
  n_ov_v      <- numeric(ncells_ok)
  med_isize_v <- numeric(ncells_ok)

  for (j in seq_along(ok_idx)) {
    i    <- ok_idx[j]
    df_i <- results[[i]]$df

    if (nrow(df_i) != nbins) {
      warning(sprintf("Cell '%s' bin mismatch (%d vs %d) — dropping.",
                      results[[i]]$cell_id, nrow(df_i), nbins), call. = FALSE)
      cids[j] <- NA_character_
      next
    }

    reads_mat[, j]    <- df_i$read_counts
    overlaps_mat[, j] <- df_i$overlaps
    maxov_mat[, j]    <- df_i$max_overlaps
    isize_mat[, j]    <- df_i$mean_isize
    cids[j]           <- results[[i]]$cell_id
    n_reads_v[j]      <- sum(df_i$read_counts, na.rm = TRUE)
    n_ov_v[j]         <- sum(df_i$overlaps, na.rm = TRUE)
    med_isize_v[j]    <- median(df_i$mean_isize, na.rm = TRUE)
  }

  keep <- !is.na(cids)
  if (sum(keep) == 0L) stop("No cells with matching bin coordinates.")

  cids_k <- cids[keep]
  colnames(reads_mat)    <- cids_k
  colnames(overlaps_mat) <- cids_k
  colnames(maxov_mat)    <- cids_k
  colnames(isize_mat)    <- cids_k

  new_splat(
    reads        = reads_mat[, keep, drop = FALSE],
    overlaps     = overlaps_mat[, keep, drop = FALSE],
    max_overlaps = maxov_mat[, keep, drop = FALSE],
    mean_isize   = isize_mat[, keep, drop = FALSE],
    bin_coords   = bin_coords,
    cell_meta    = data.frame(
      cell_id      = cids_k,
      bam_path     = NA_character_,
      n_reads      = n_reads_v[keep],
      n_overlaps   = n_ov_v[keep],
      median_isize = med_isize_v[keep],
      stringsAsFactors = FALSE
    ),
    params = list(
      genome    = genome,
      binsize   = as.integer(binsize),
      mapq      = as.integer(mapq),
      max_isize = as.integer(max_isize),
      tn5_trim  = as.integer(tn5_trim),
      source    = "splat_collect",
      csv_dir   = normalizePath(csv_dir),
      timestamp = Sys.time()
    )
  )
}


#' Set up a Snakemake workflow directory for SPLAT
#'
#' Creates a self-contained Snakemake project with the C++ source code,
#' `Makefile`, `Snakefile`, `config.yml`, and BAM manifest. The workflow
#' compiles a standalone binary (`splat_process`) that processes BAM files
#' without any R dependency at runtime.
#'
#' @param bam_file_list Character vector of BAM file paths.
#' @param outdir  Character. Workflow directory to create (default
#'   `"splat_snakemake"`).
#' @param binsize Integer. Written to `config.yml`.
#' @param mapq    Integer. Written to `config.yml`.
#' @param max_isize Integer. Written to `config.yml`.
#' @param tn5_trim  Integer. Written to `config.yml`.
#' @param genome    Character. Written to `config.yml`.
#'
#' @return Invisibly, the path to the Snakefile.
#'
#' @details
#' After running this function, `cd` into `outdir` and execute:
#'
#' \preformatted{
#' # 1. Compile the binary
#' make
#'
#' # 2. Run locally
#' snakemake --cores 8
#'
#' # Or on a cluster:
#' snakemake --jobs 100 --cluster "bsub -q medium -n 1 -M 8000 ..."
#' snakemake --jobs 100 --cluster "sbatch --mem=8G --time=04:00:00 ..."
#' }
#'
#' Then collect in R:
#' \preformatted{
#' sp <- splat_collect("splat_snakemake/csv/", genome = "hg38")
#' }
#'
#' @examples
#' \dontrun{
#' bams <- list.files("bams/", "\\.bam$", full.names = TRUE)
#' splat_setup_snakemake(bams, outdir = "splat_run_01", genome = "hg38")
#' }
#'
#' @export
splat_setup_snakemake <- function(bam_file_list,
                                  outdir    = "splat_snakemake",
                                  binsize   = 500000L,
                                  mapq      = 30L,
                                  max_isize = 1000L,
                                  tn5_trim  = 10L,
                                  genome    = "hg38") {

  bam_file_list <- as.character(bam_file_list)
  n <- length(bam_file_list)
  if (n == 0L) stop("Empty bam_file_list.")

  # Create output directories
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(outdir, "src"), showWarnings = FALSE)
  dir.create(file.path(outdir, "csv"), showWarnings = FALSE)
  dir.create(file.path(outdir, "logs"), showWarnings = FALSE)

  # ---- locate bundled templates ---------------------------------------------
  template_dir <- system.file("snakemake", package = "splat")
  if (!nzchar(template_dir)) {
    stop("Cannot find bundled Snakemake templates. Is the splat package installed?")
  }

  # ---- copy workflow files --------------------------------------------------
  file.copy(file.path(template_dir, "Snakefile"),
            file.path(outdir, "Snakefile"), overwrite = TRUE)
  file.copy(file.path(template_dir, "Makefile"),
            file.path(outdir, "Makefile"), overwrite = TRUE)
  file.copy(file.path(template_dir, "main.cpp"),
            file.path(outdir, "main.cpp"), overwrite = TRUE)

  # ---- copy C++ source files into outdir/src/ -------------------------------
  pkg_src <- system.file("src", package = "splat")

  # When using devtools::load_all(), the src files are in the package root.
  # When installed, they may not be in inst/src. Fall back to the package dir.
  if (!nzchar(pkg_src) || !file.exists(file.path(pkg_src, "process_bam.cpp"))) {
    # Try the package source directory (devtools::load_all scenario)
    pkg_root <- system.file(package = "splat")
    pkg_src  <- file.path(pkg_root, "src")
  }

  src_files <- c("process_bam.cpp", "process_bam.h")
  for (f in src_files) {
    src_path <- file.path(pkg_src, f)
    if (file.exists(src_path)) {
      file.copy(src_path, file.path(outdir, "src", f), overwrite = TRUE)
    } else {
      warning("Source file not found: ", src_path,
              "\n  Copy process_bam.cpp and process_bam.h into ",
              file.path(outdir, "src/"), " manually.", call. = FALSE)
    }
  }

  # ---- write BAM manifest ---------------------------------------------------
  manifest_path <- file.path(outdir, "bam_manifest.txt")
  writeLines(bam_file_list, manifest_path)

  # ---- write config.yml with user parameters --------------------------------
  config_lines <- c(
    "# Auto-generated by splat::splat_setup_snakemake()",
    sprintf("# %d BAM files, %s", n, Sys.time()),
    "",
    'bam_manifest: "bam_manifest.txt"',
    "",
    sprintf("binsize: %d", as.integer(binsize)),
    sprintf("mapq: %d", as.integer(mapq)),
    sprintf("max_isize: %d", as.integer(max_isize)),
    sprintf("tn5_trim: %d", as.integer(tn5_trim)),
    sprintf('genome: "%s"', genome),
    "",
    'csv_dir: "csv"',
    'binary: "./splat_process"'
  )
  writeLines(config_lines, file.path(outdir, "config.yml"))

  # ---- summary --------------------------------------------------------------
  message(sprintf("splat_setup_snakemake: wrote workflow to %s/", outdir))
  message(sprintf("  %d BAM files in bam_manifest.txt", n))
  message(sprintf("  binsize=%d, mapq=%d, max_isize=%d, tn5_trim=%d",
                  binsize, mapq, max_isize, tn5_trim))
  message("")
  message("To run:")
  message(sprintf("  cd %s", outdir))
  message("  make                                   # compile binary")
  message("  snakemake --cores 8                    # local")
  message('  snakemake --jobs 100 --cluster "..."    # HPC')
  message("")
  message("Then collect in R:")
  message(sprintf('  sp <- splat_collect("%s/csv/", genome = "%s")',
                  outdir, genome))

  invisible(file.path(outdir, "Snakefile"))
}
