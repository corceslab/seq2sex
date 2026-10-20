#' Extract male-associated/female-associated signal from a WGS BAM/CRAM
#'
#' Uses `samtools idxstats`, which reads only the BAM/CRAM index (fast, no
#' need to scan reads) to get mapped-read counts per contig. Requires the
#' file to already be indexed (`.bai`/`.crai`) and `samtools` on PATH --
#' see `checkDependencies()`.
#'
#' @param bam_file path to an indexed BAM or CRAM file.
#' @param markers a markers tibble from `getSexMarkers(assay = "WGS", ...)`,
#'   with columns `chrom`, `class` (`"female"`, `"male"`).
#'
#' @return a one-row tibble: `replicate` (`bam_file`'s basename), `male_signal`,
#'   `female_signal` -- each the mean of (mapped reads / contig length) across
#'   that class's contigs, so chromosome-length differences don't bias the
#'   ratio the way raw read counts would -- and `evidence_ok`. Female-associated
#'   (chrX) signal should essentially never be zero in real WGS data, so
#'   `evidence_ok` is `FALSE` whenever `female_signal` is 0 (which
#'   `predictSex()` then labels `"insufficient_evidence"`).
#'
#' @export
extractWGS <- function(bam_file, 
                       markers) {
  checkDependencies("WGS")

  replicate_name <- tools::file_path_sans_ext(basename(bam_file))

  idx_file <- tempfile(fileext = ".idxstats.txt")
  on.exit(unlink(idx_file), add = TRUE)

  status <- system2("samtools", c("idxstats", shQuote(bam_file)), stdout = idx_file)
  if (status != 0 || !file.exists(idx_file)) {
    stop("samtools idxstats failed for ", bam_file,
         " (is it indexed? .bai/.crai must be present alongside it)", call. = FALSE)
  }

  idx <- utils::read.delim(idx_file, header = FALSE,
                            col.names = c("chrom", "length", "n_mapped", "n_unmapped"))

  .summariseWGS(idx, markers, replicate_name, bam_file)
}
