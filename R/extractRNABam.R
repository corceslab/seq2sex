#' Extract RNA signal from a BAM file
#'
#' Counts reads on each marker gene in an indexed RNA-seq BAM or CRAM file
#' and returns the male- and female-associated marker signal (CPM). The
#' whole file is one sample. Needs `samtools` on `PATH` (see
#' [checkDependencies()]). Most users call it through [predictSex()].
#'
#' @param bam_file path to an indexed (`.bai`/`.crai`) BAM or CRAM file of
#'   RNA-seq reads from one sample (bulk or single-cell).
#' @param markers a markers tibble from
#'   `getSexMarkers(modality = "RNA", genome_build = ...)`, with columns
#'   `chrom`, `start`, `end`, `class` and `gene`.
#' @param reported_sex optional: the file's reported sex (one value), added
#'   as a `reported_sex` column.
#' @param min_marker_reads_per_sample minimum reads on the marker genes (both
#'   classes together) for `evidence_ok = TRUE`. Default 20. Not applied
#'   when the file has none of one class's chromosomes.
#'
#' @return a one-row tibble with the columns of [extractRNA()] except
#'   `n_cells`. `sample` is the file name, or the folder name for a standard
#'   aligner name such as `possorted_genome_bam.bam`. `library_size` counts
#'   the reads that pass the filters below.
#'   The counts behind the signal, one row per sample and marker, are
#'   attached as the attribute `marker_counts` (see [predictSex()]).
#'
#' @details
#' **Counting.** A read counts for a gene if it overlaps the gene's span
#' (introns included), on either strand. Unmapped, secondary, supplementary
#' and duplicate reads and reads with mapping quality below 10 are dropped.
#' Each mate of a pair counts once. Getting the library size reads the
#' whole file (a few minutes for a large file).
#'
#' **CRAM files.** No reference genome is needed. If `samtools` still fails,
#' make the reference available (e.g. with `REF_PATH`) or convert to BAM.
#'
#' **Chromosome names.** `"chrX"` matches `"X"`, and the other way round.
#'
#' **Missing chromosome.** Some references leave out chrY for female data.
#' If none of one class's chromosomes are in the file, that signal is set to
#' 0 with a warning and [predictSex()] calls sex from the other class.
#'
#' **Pooled files.** A file with cells from several donors is counted as one
#' sample. Split it by donor first, or use [extractRNA()] on a cell x gene
#' matrix.
#'
#' @examples
#' \dontrun{
#' # needs samtools and an indexed BAM file of RNA-seq reads
#' markers <- getSexMarkers(species = "human", modality = "RNA", genome_build = "hg38")
#' extractRNABam("sample1.bam", markers)
#' }
#'
#' @export
extractRNABam <- function(bam_file,
                          markers,
                          reported_sex = NULL,
                          min_marker_reads_per_sample = 20) {
  .checkMinMarkerReads(min_marker_reads_per_sample)
  .checkOneReportedSex(reported_sex)
  .requireTools("samtools", "to read an RNA BAM or CRAM file")
  if (!all(c("chrom", "start", "end", "class") %in% names(markers))) {
    stop("For a BAM file, the markers need gene coordinates (chrom, start and end columns). ",
         "Use getSexMarkers(modality = \"RNA\", genome_build = ...) or give female_markers and ",
         "male_markers as data frames with chrom, start and end.", call. = FALSE)
  }
  sample_name <- .sampleNameFromPath(bam_file)
  # also stops if the file does not exist
  idx <- .samtoolsIdxstats(bam_file)
  # CPM denominator: every read that passes the filters used for the marker
  # genes (one pass over the file)
  library_size <- .samtoolsCount(bam_file, NULL, NULL, NULL, .MIN_BAM_MAPPING_QUALITY)

  markers <- tibble::as_tibble(markers)
  if (!"gene" %in% names(markers)) {
    markers$gene <- paste0(markers$chrom, ":", markers$start, "-", markers$end)
  }
  markers$bam_chrom <- .matchChromNames(markers$chrom, idx$chrom)

  measured <- markers[!is.na(markers$bam_chrom), , drop = FALSE]
  reads <- vapply(seq_len(nrow(measured)), function(i) {
    .samtoolsCount(bam_file, measured$bam_chrom[i], measured$start[i], measured$end[i], .MIN_BAM_MAPPING_QUALITY)
  }, numeric(1))
  # A gene annotated at several places counts all of them
  gene_reads <- tapply(reads, measured$gene, sum)

  .withOneReportedSex(.summariseRNABam(gene_reads, library_size, markers, sample_name, bam_file,
                                      min_marker_reads_per_sample = min_marker_reads_per_sample), reported_sex)
}

# Mapped reads per chromosome from the file's index
.samtoolsIdxstats <- function(bam_file) {
  if (!file.exists(bam_file)) stop("File not found: ", bam_file, call. = FALSE)
  out <- suppressWarnings(system2("samtools", c("idxstats", shQuote(bam_file)),
                                  stdout = TRUE, stderr = FALSE))
  status <- attr(out, "status")
  if ((!is.null(status) && status != 0) || length(out) == 0) {
    stop("samtools idxstats failed for ", bam_file,
         " (is it indexed? .bai/.crai must be present alongside it)", call. = FALSE)
  }
  idx <- utils::read.delim(text = out, header = FALSE,
                           col.names = c("chrom", "length", "n_mapped", "n_unmapped"),
                           colClasses = c("character", "numeric", "numeric", "numeric"))
  idx[idx$chrom != "*", , drop = FALSE]
}

# Reads overlapping one region (BED start, 0-based, end exclusive), or in
# the whole file when chrom is NULL. Flags left out: unmapped (0x4),
# secondary (0x100), duplicate (0x400), supplementary (0x800). Only the
# fields needed for counting are decoded (name, flag, position, mapping
# quality, CIGAR), so a CRAM file needs no reference.
.samtoolsCount <- function(bam_file, chrom, start, end, min_mapq) {
  region <- if (is.null(chrom)) NULL else sprintf("%s:%.0f-%.0f", chrom, start + 1, end)
  err <- tempfile()
  on.exit(unlink(err), add = TRUE)
  out <- suppressWarnings(system2("samtools",
                                  c("view", "-c", "-F", "0xD04", "-q", min_mapq,
                                    "--input-fmt-option", "required_fields=0x3f",
                                    shQuote(bam_file), if (!is.null(region)) shQuote(region)),
                                  stdout = TRUE, stderr = err))
  status <- attr(out, "status")
  n <- suppressWarnings(as.numeric(out[1]))
  if ((!is.null(status) && status != 0) || is.na(n)) {
    msg <- if (file.exists(err)) utils::head(readLines(err, warn = FALSE), 3) else character(0)
    stop("samtools view failed for ", bam_file, if (!is.null(region)) paste0(" at ", region), ".",
         if (length(msg)) paste0(" samtools said: ", paste(msg, collapse = " ")),
         if (grepl("\\.cram$", bam_file, ignore.case = TRUE))
           paste0(" For a CRAM file, samtools may need the reference genome the file was compressed with: ",
                  "make it available (for example with the REF_PATH environment variable), or convert the ",
                  "file to BAM."),
         call. = FALSE)
  }
  n
}

# Marker chromosome names as they appear in the file ("chrX" <-> "X"); NA
# when the chromosome is not in the file
.matchChromNames <- function(chrom, file_chroms) {
  vapply(chrom, function(cc) {
    cands <- c(cc, sub("^chr", "", cc), paste0("chr", cc))
    hit <- cands[cands %in% file_chroms]
    if (length(hit) == 0) NA_character_ else hit[1]
  }, character(1), USE.NAMES = FALSE)
}

# Per-gene read counts of one file -> one row with the columns of
# extractRNABam() (see there)
.summariseRNABam <- function(gene_reads, library_size, markers, sample_name, bam_file = sample_name,
                             min_marker_reads_per_sample = .DEFAULT_MIN_MARKER_READS_PER_SAMPLE[["RNA"]]) {
  male_genes <- intersect(unique(markers$gene[markers$class == "male"]), names(gene_reads))
  female_genes <- intersect(unique(markers$gene[markers$class == "female"]), names(gene_reads))
  male_absent <- length(male_genes) == 0
  female_absent <- length(female_genes) == 0
  if (male_absent && female_absent) {
    stop("None of the marker chromosomes (", paste(unique(markers$chrom), collapse = ", "),
         ") were found in ", bam_file, ". Check that the file was aligned to a genome of the ",
         "species given, with the sex chromosomes included.", call. = FALSE)
  }
  absent_class <- NA_character_
  if (male_absent || female_absent) {
    absent_class <- if (male_absent) "male" else "female"
    present_class <- if (male_absent) "female" else "male"
    warning(
      "None of the ", absent_class, "-associated marker chromosomes (",
      paste(unique(markers$chrom[markers$class == absent_class]), collapse = ", "),
      ") are in ", bam_file, ", so the ", absent_class, "-associated signal is set to zero and ",
      "sex is called from the ", present_class, "-associated signal alone (see ",
      "`absent_marker_class`). This is expected if the file was aligned to a reference without ",
      "that chromosome; check the calls otherwise.", call. = FALSE)
  }

  cpm <- if (library_size > 0) gene_reads / library_size * 1e6 else gene_reads * 0
  n_male_present <- sum(gene_reads[male_genes] > 0)
  n_female_present <- sum(gene_reads[female_genes] > 0)
  n_total_present <- n_male_present + n_female_present
  # With one class absent the minimum is not applied (see .summariseRNA())
  marker_reads <- sum(gene_reads[c(male_genes, female_genes)])
  reads_ok <- if (male_absent || female_absent) TRUE else marker_reads >= min_marker_reads_per_sample && marker_reads > 0

  result <- tibble::tibble(
    sample = sample_name,
    male_signal = if (male_absent) 0 else mean(cpm[male_genes]),
    female_signal = if (female_absent) 0 else mean(cpm[female_genes]),
    library_size = library_size,
    marker_reads = marker_reads,
    n_male_genes_present = n_male_present,
    n_female_genes_present = n_female_present,
    n_total_genes_present = n_total_present,
    n_male_genes_measured = length(male_genes),
    n_female_genes_measured = length(female_genes),
    evidence_ok = reads_ok && library_size > 0,
    absent_marker_class = absent_class
  )
  genes <- c(female_genes, male_genes)
  .setMarkerCounts(result, .markerCountsTable(matrix(as.numeric(gene_reads[genes]), ncol = 1), genes,
                                              rep(c("female", "male"), c(length(female_genes), length(male_genes))),
                                              sample_name))
}
