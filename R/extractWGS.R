#' Extract male-associated/female-associated/control signal from a WGS BAM/CRAM
#'
#' Uses `samtools idxstats`, which reads only the BAM/CRAM index (fast, no
#' need to scan reads) to get mapped-read counts per contig. Requires the
#' file to already be indexed (`.bai`/`.crai`) and `samtools` on PATH --
#' see `checkDependencies()`.
#'
#' @param bam_file path to an indexed BAM or CRAM file.
#' @param markers a markers tibble from `getSexMarkers(assay = "wgs", ...)`,
#'   with columns `chrom`, `class` (`"female"`, `"male"`, `"autosome_control"`).
#' @param sample_name sample identifier; defaults to `bam_file`'s basename.
#'
#' @return a one-row tibble: `sample`, `male_signal`, `female_signal`,
#'   `control_signal` -- each the mean of (mapped reads / contig length)
#'   across that class's contigs, so chromosome-length differences don't
#'   bias the ratio the way raw read counts would.
#'
#' @export
extractWGS <- function(bam_file, markers, sample_name = NULL) {
  checkDependencies("wgs")

  if (is.null(sample_name)) {
    sample_name <- tools::file_path_sans_ext(basename(bam_file))
  }

  idx_file <- tempfile(fileext = ".idxstats.txt")
  on.exit(unlink(idx_file), add = TRUE)

  status <- system2("samtools", c("idxstats", shQuote(bam_file)), stdout = idx_file)
  if (status != 0 || !file.exists(idx_file)) {
    stop("samtools idxstats failed for ", bam_file,
         " (is it indexed? .bai/.crai must be present alongside it)", call. = FALSE)
  }

  idx <- utils::read.delim(idx_file, header = FALSE,
                            col.names = c("chrom", "length", "n_mapped", "n_unmapped"))

  merged <- merge(markers, idx, by = "chrom")
  if (nrow(merged) == 0) {
    stop("None of the marker chroms were found in ", bam_file,
         "'s header -- check that markers' genome_build matches this BAM.", call. = FALSE)
  }
  merged$rate <- merged$n_mapped / merged$length

  agg <- stats::aggregate(rate ~ class, data = merged, FUN = mean)
  get_class <- function(cls) {
    v <- agg$rate[agg$class == cls]
    if (length(v) == 0) 0 else v
  }

  tibble::tibble(
    sample = sample_name,
    male_signal = get_class("male"),
    female_signal = get_class("female"),
    control_signal = get_class("autosome_control")
  )
}

#' Run extractWGS() over a manifest of BAM/CRAM files
#'
#' One row per file. Each file is independent, so this parallelizes via
#' `pbmcapply::pbmclapply()`.
#'
#' @inheritParams extractATACBatch
#' @param bam_files character vector of BAM/CRAM paths.
#' @export
extractWGSBatch <- function(bam_files, markers, n_cores = NULL) {
  if (!requireNamespace("pbmcapply", quietly = TRUE)) {
    stop("Package 'pbmcapply' is required for extractWGSBatch() (install.packages('pbmcapply'))", call. = FALSE)
  }
  if (is.null(n_cores)) {
    n_cores <- max(1, parallel::detectCores() - 2)
  }
  
  results <- pbmcapply::pbmclapply(bam_files, FUN = function(f) {
    tryCatch(
      dplyr::mutate(extractWGS(f, markers), error = NA_character_),
      error = function(e) tibble::tibble(
        sample = tools::file_path_sans_ext(basename(f)),
        male_signal = NA_real_, female_signal = NA_real_, control_signal = NA_real_,
        error = conditionMessage(e)
      )
    )
  }, mc.cores = n_cores)
  
  dplyr::bind_rows(results)
}
