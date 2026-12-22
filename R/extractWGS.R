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
#' @param min_marker_reads_per_replicate minimum number of mapped reads on the marker
#'   chromosomes (chrX and chrY together) for the replicate to be called.
#'   Default 500. Real whole-genome data has far more, so this only catches
#'   almost empty files.
#'
#' @return a one-row tibble: `replicate` (the replicate name, from the file
#'   name, or from the folder name when the file has a standard aligner name
#'   such as `possorted_bam.bam`), `male_signal` and `female_signal` (mapped
#'   reads per base, averaged over the chromosomes of that class, so
#'   chromosome length does not bias the ratio), `marker_reads` (mapped reads
#'   on the marker chromosomes) and `evidence_ok`. chrX signal should never
#'   be zero in real WGS data, so `evidence_ok` is `FALSE` when
#'   `female_signal` is 0 or `marker_reads` is below `min_marker_reads_per_replicate`, and `predictSex()` labels the replicate
#'   `"insufficient_evidence"`.
#'
#' @details
#' **Chromosome names.** `"chrX"` in the markers also matches `"X"` in the
#' file, and the other way round.
#'
#' @examples
#' # needs samtools
#' if (nzchar(Sys.which("samtools"))) {
#'   bam <- system.file("extdata", "sample_data", "WGS", "HG00096.chrXY.subset.bam",
#'                      package = "seq2sex")
#'   # the example files hold only a small subset of reads, so the minimum is lowered
#'   extractWGS(bam, getSexMarkers(species = "human", assay = "WGS"),
#'              min_marker_reads_per_replicate = 100)
#' }
#'
#' @export
extractWGS <- function(bam_file, 
                       markers,
                       min_marker_reads_per_replicate = 500) {
  .checkMinMarkerReads(min_marker_reads_per_replicate)
  checkDependencies("WGS")
  idx <- .samtoolsIdxstats(bam_file)
  .summariseWGS(idx, markers, .replicateNameFromPath(bam_file), bam_file, min_marker_reads_per_replicate = min_marker_reads_per_replicate)
}
