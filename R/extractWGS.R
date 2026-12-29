#' Extract WGS signal
#'
#' Reads mapped-read counts per chromosome from a BAM/CRAM index with
#' `samtools idxstats`, so no reads are scanned. The file must be indexed
#' (`.bai`/`.crai`) and `samtools` must be on `PATH` (see
#' [checkDependencies()]). Most users call it through [predictSex()].
#'
#' @param bam_file path to an indexed BAM or CRAM file.
#' @param markers a markers tibble from `getSexMarkers(assay = "WGS", ...)`,
#'   with columns `chrom` and `class` (`"female"` or `"male"`).
#' @param min_marker_reads_per_sample minimum mapped reads on the marker
#'   chromosomes (chrX and chrY together) for the sample to be called.
#'   Default 500, which only catches nearly empty files.
#'
#' @return a one-row tibble:
#'   \itemize{
#'     \item `sample`: from the file name, or the folder name for a standard
#'     aligner name such as `possorted_bam.bam`;
#'     \item `male_signal`, `female_signal`: mapped reads per base, averaged
#'     over the class's chromosomes (so chromosome length does not bias the
#'     ratio);
#'     \item `marker_reads`: mapped reads on the marker chromosomes;
#'     \item `evidence_ok`: `FALSE` if `female_signal` is 0 (chrX should
#'     never be empty) or `marker_reads` is below
#'     `min_marker_reads_per_sample`.
#'   }
#'
#' @details
#' `"chrX"` in the markers matches `"X"` in the file, and the other way
#' round.
#'
#' @examples
#' # needs samtools
#' if (nzchar(Sys.which("samtools"))) {
#'   bam <- system.file("extdata", "sample_data", "WGS", "HG00096.chrXY.subset.bam",
#'                      package = "seq2sex")
#'   extractWGS(bam, getSexMarkers(species = "human", assay = "WGS"))
#' }
#'
#' @export
extractWGS <- function(bam_file, 
                       markers,
                       min_marker_reads_per_sample = 500) {
  .checkMinMarkerReads(min_marker_reads_per_sample)
  .requireTools("samtools", "to read a WGS BAM or CRAM file")
  idx <- .samtoolsIdxstats(bam_file)
  .summariseWGS(idx, markers, .sampleNameFromPath(bam_file), bam_file, min_marker_reads_per_sample = min_marker_reads_per_sample)
}
