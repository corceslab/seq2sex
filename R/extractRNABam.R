#' Extract RNA signal from a BAM file
#'
#' Counts the reads that fall on each marker gene in an aligned RNA-seq BAM
#' or CRAM file and returns the male- and female-associated marker signal (in
#' CPM) of the file, in the same form as `extractRNA()`. The whole file is one
#' replicate. The file must be indexed (`.bai`/`.crai`) and `samtools` must be
#' on `PATH` (see `checkDependencies()`).
#'
#' @param bam_file path to an indexed BAM or CRAM file of RNA-seq reads
#'   (bulk, or single-cell/single-nucleus with all the cells of one
#'   replicate).
#' @param markers a markers tibble with gene coordinates, from
#'   `getSexMarkers(assay = "RNA", genome_build = ...)`: columns `chrom`,
#'   `start`, `end`, `class` (`"female"` or `"male"`) and `gene`.
#' @param min_mapq minimum mapping quality of a counted read. Default 10,
#'   which leaves out reads that align equally well elsewhere (several
#'   Y-linked marker genes have a close copy on chrX).
#' @param min_total_signal minimum number of mapped reads in the file.
#'   Default 0 (off).
#' @param min_markers_in_replicate minimum number of marker genes (male and
#'   female combined) with at least one read. Default 1.
#'
#' @return a one-row tibble: `replicate` (the file name without its
#'   extension), `male_signal` and `female_signal` (mean CPM over the marker
#'   genes of that class), `library_size` (mapped reads in the file),
#'   `n_male_genes_present`, `n_female_genes_present`, `n_total_genes_present`
#'   (marker genes with at least one read), `n_male_genes_measured`,
#'   `n_female_genes_measured` (marker genes on a chromosome found in the
#'   file), `evidence_ok` (all minimums met) and `absent_marker_class` (`NA`,
#'   or `"male"`/`"female"` if the file has none of that class's
#'   chromosomes).
#'
#' @details
#' **Counting.** A read is counted for a gene when it overlaps the gene's
#' span (introns included, so nuclear RNA is counted too), on either strand.
#' Unmapped, secondary, supplementary and duplicate-flagged reads are left
#' out, and so are reads below `min_mapq`. Each mate of a read pair counts
#' once. CPM is relative to all mapped reads in the file (from the index).
#'
#' **Chromosome names.** `"chrX"` in the markers also matches `"X"` in the
#' file, and the other way round.
#'
#' **A chromosome missing from the file.** Some references leave out chrY
#' for female samples. If none of one class's chromosomes are in the file,
#' that class's signal is set to zero with a warning, and `predictSex()`
#' calls sex from the other class alone (see `absent_marker_class` and
#' `predictSex()`'s `male_threshold`).
#'
#' **Pooled files.** A file that holds cells from several donors (e.g. one
#' multiplexed single-cell run) is counted as one replicate. Split it by
#' donor first, or count from a cell-by-gene matrix with `extractRNA()`.
#'
#' @examples
#' \dontrun{
#' markers <- getSexMarkers(species = "human", assay = "RNA", genome_build = "hg38")
#' extractRNABam("sample1.bam", markers)
#' }
#'
#' @export
extractRNABam <- function(bam_file,
                          markers,
                          min_mapq = 10,
                          min_total_signal = 0,
                          min_markers_in_replicate = 1) {
  checkDependencies("RNA")
  if (!all(c("chrom", "start", "end", "class") %in% names(markers))) {
    stop("For a BAM file, the markers need gene coordinates (chrom, start and end columns). ",
         "Use getSexMarkers(assay = \"RNA\", genome_build = ...) or give female_markers and ",
         "male_markers as data frames with chrom, start and end.", call. = FALSE)
  }
  if (!file.exists(bam_file)) stop("File not found: ", bam_file, call. = FALSE)
  replicate_name <- tools::file_path_sans_ext(basename(bam_file))

  idx <- .samtoolsIdxstats(bam_file)
  library_size <- sum(idx$n_mapped)

  markers <- tibble::as_tibble(markers)
  if (!"gene" %in% names(markers)) {
    markers$gene <- paste0(markers$chrom, ":", markers$start, "-", markers$end)
  }
  markers$bam_chrom <- .matchChromNames(markers$chrom, idx$chrom)

  measured <- markers[!is.na(markers$bam_chrom), , drop = FALSE]
  reads <- vapply(seq_len(nrow(measured)), function(i) {
    .samtoolsCount(bam_file, measured$bam_chrom[i], measured$start[i], measured$end[i], min_mapq)
  }, numeric(1))
  # A gene annotated at several places counts all of them
  gene_reads <- tapply(reads, measured$gene, sum)

  .summariseRNABam(gene_reads, library_size, markers, replicate_name, bam_file,
                   min_total_signal = min_total_signal,
                   min_markers_in_replicate = min_markers_in_replicate)
}

# Mapped reads per chromosome from the file's index
.samtoolsIdxstats <- function(bam_file) {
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

# Reads overlapping one region (BED start, 0-based, end exclusive). Flags
# left out: unmapped (0x4), secondary (0x100), duplicate (0x400),
# supplementary (0x800).
.samtoolsCount <- function(bam_file, chrom, start, end, min_mapq, flags = "0xD04") {
  region <- sprintf("%s:%.0f-%.0f", chrom, start + 1, end)
  out <- suppressWarnings(system2("samtools",
                                  c("view", "-c", "-F", flags, "-q", min_mapq,
                                    shQuote(bam_file), shQuote(region)),
                                  stdout = TRUE, stderr = FALSE))
  status <- attr(out, "status")
  n <- suppressWarnings(as.numeric(out[1]))
  if ((!is.null(status) && status != 0) || is.na(n)) {
    stop("samtools view failed for ", bam_file, " at ", region, ".", call. = FALSE)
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

# Per-gene read counts of one file -> one row in the form of extractRNA()
.summariseRNABam <- function(gene_reads, library_size, markers, replicate_name,
                             bam_file = replicate_name, min_total_signal = 0,
                             min_markers_in_replicate = 1) {
  male_genes <- intersect(unique(markers$gene[markers$class == "male"]), names(gene_reads))
  female_genes <- intersect(unique(markers$gene[markers$class == "female"]), names(gene_reads))
  male_absent <- length(male_genes) == 0
  female_absent <- length(female_genes) == 0
  if (male_absent && female_absent) {
    stop("None of the marker chromosomes (", paste(unique(markers$chrom), collapse = ", "),
         ") were found in ", bam_file, ". Check that genome_build matches the genome this file ",
         "was aligned to.", call. = FALSE)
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
  genes_ok <- if (male_absent || female_absent) TRUE else n_total_present >= min_markers_in_replicate

  tibble::tibble(
    replicate = replicate_name,
    male_signal = if (male_absent) 0 else mean(cpm[male_genes]),
    female_signal = if (female_absent) 0 else mean(cpm[female_genes]),
    library_size = library_size,
    n_male_genes_present = n_male_present,
    n_female_genes_present = n_female_present,
    n_total_genes_present = n_total_present,
    n_male_genes_measured = length(male_genes),
    n_female_genes_measured = length(female_genes),
    evidence_ok = genes_ok && library_size > 0 && library_size >= min_total_signal,
    absent_marker_class = absent_class
  )
}
