#' Extract WGS signal
#'
#' Gets mapped-read counts per chromosome from a BAM/CRAM index with
#' `samtools idxstats`, so no reads are scanned. The file must be indexed
#' (`.bai`/`.crai`) and `samtools` must be on `PATH` (see
#' `checkDependencies()`).
#'
#' @param bam_file path to an indexed BAM or CRAM file.
#' @param markers a markers tibble from `getSexMarkers(assay = "WGS", ...)`,
#'   with columns `chrom` and `class` (`"female"` or `"male"`).
#'
#' @return a one-row tibble: `replicate` (the file name without its
#'   extension), `male_signal` and `female_signal` (mapped reads per base,
#'   averaged over the chromosomes of that class, so chromosome length does
#'   not bias the ratio), and `evidence_ok`. chrX signal should never be zero
#'   in real WGS data, so `evidence_ok` is `FALSE` when `female_signal` is 0,
#'   and `predictSex()` labels the sample `"insufficient_evidence"`.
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
