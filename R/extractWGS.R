#' Extract Y/X/control signal from a WGS BAM/CRAM
#'
#' NOTE: unlike the ATAC extractor, there was no existing WGS script to
#' port -- this is a new design following the same pattern (length-
#' normalized signal per marker class, fed into the shared `classifySex()`),
#' and has not yet been validated against known-sex samples. Treat the
#' `wgs` defaults in `predictSex()` as a starting point, not a validated
#' threshold, until you've checked it against samples of known sex.
#'
#' Uses `samtools idxstats`, which reads only the BAM/CRAM index (fast, no
#' need to scan reads) to get mapped-read counts per contig. Requires the
#' file to already be indexed (`.bai`/`.crai`) and `samtools` on PATH --
#' see `checkDependencies()`.
#'
#' @param bam_file path to an indexed BAM or CRAM file.
#' @param markers a markers tibble from `getSexMarkers(assay = "wgs", ...)`,
#'   with columns `chrom`, `class` (`"x"`, `"y"`, `"autosome_control"`).
#' @param sample_name sample identifier; defaults to `bam_file`'s basename.
#'
#' @return a one-row tibble: `sample`, `y_signal`, `x_signal`,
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
    y_signal = get_class("y"),
    x_signal = get_class("x"),
    control_signal = get_class("autosome_control")
  )
}

#' Run extractWGS() over a manifest of BAM/CRAM files
#'
#' Same parallelization note as `extractATACBatch()`: one row per
#' file, independent, swap `apply_fun` for parallel/furrr as needed.
#'
#' @inheritParams extractATACBatch
#' @param bam_files character vector of BAM/CRAM paths.
#' @export
extractWGSBatch <- function(bam_files, markers, apply_fun = lapply) {
  results <- apply_fun(bam_files, function(f) {
    tryCatch(
      dplyr::mutate(extractWGS(f, markers), error = NA_character_),
      error = function(e) tibble::tibble(
        sample = tools::file_path_sans_ext(basename(f)),
        y_signal = NA_real_, x_signal = NA_real_, control_signal = NA_real_,
        error = conditionMessage(e)
      )
    )
  })
  dplyr::bind_rows(results)
}
