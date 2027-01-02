#' Extract ATAC signal
#'
#' Counts fragments in the male and female marker regions of an ATAC
#' fragment file, BAM or CRAM file, or count matrix, giving one row per
#' sample. Most users call this through [predictSex()].
#'
#' @details
#' **Fragment files** need `bedtools`, and `tabix` if indexed (see
#' `checkDependencies()`). A tabix index (`.tbi` or `.csi`) makes reading faster. A fragment
#' counts once per region it overlaps. Chromosome names match with or
#' without the `chr` prefix. For a pooled, multi-donor file, give
#' `cell_metadata` (or `barcode_labels` and `sample_labels`) to get one row
#' per sample.
#'
#' **BAM and CRAM files** must be indexed and need only `samtools`. A
#' properly paired read pair counts as one fragment. Reads with mapping
#' quality below 10, and unmapped, secondary, supplementary and duplicate
#' reads, are left out. The file is one sample. To split a pooled file, use
#' its fragment file with `cell_metadata`.
#'
#' **Count matrices** (a Cell Ranger matrix folder or `.h5`, `.mtx`, `.h5ad`,
#' or a table with one region per row) are passed to [extractATACMatrix()].
#'
#' @param input path to a fragment file (`*.tsv.gz`, gzipped or plain),
#'   an indexed BAM or CRAM file, or a count matrix. Without
#'   `cell_metadata`, the sample is named after the file
#'   (`sample1.fragments.tsv.gz` gives `sample1`), or its folder if the name
#'   is generic (`sample1/outs/fragments.tsv.gz` gives `sample1`).
#' @param markers markers from `getSexMarkers(modality = "ATAC", ...)`, with
#'   columns `chrom`, `start`, `end`, `class` and optionally `name`.
#' @param sample_labels the sample of each cell: a column of
#'   `cell_metadata` (default: the `"sample"` column), or a vector with one
#'   value per cell. Without `cell_metadata`, give it and `barcode_labels` as
#'   vectors.
#' @param reported_sex optional reported sex. For a pooled file, one value
#'   per cell, given like `sample_labels` (default: a `"reported_sex"`
#'   column of `cell_metadata`; see [predictSex()] for how cells are
#'   combined). For a file that is one sample, one value. Added as a
#'   `reported_sex` column.
#' @param cell_metadata optional data frame with one row per cell, to split
#'   a pooled file by sample. Barcodes not in it, and cells with no sample,
#'   are dropped. Stops if no barcode matches, and warns if under 10% of the
#'   marker-region fragments match.
#' @param barcode_labels the barcode of each cell: a column of
#'   `cell_metadata` (default: the `"barcode"` column, or the row names), or a
#'   vector with one value per cell. Barcodes must be unique.
#' @param use_assay for an `.h5ad` file only: the layer to read (default
#'   `X`).
#' @param min_marker_reads_per_sample minimum marker-region fragments for a
#'   sample to be called (default 50). See [predictSex()].
#'
#' @return a tibble with one row per sample and columns `sample`,
#'   `male_signal` and `female_signal` (fragment counts), `marker_reads`
#'   (their sum), `n_female_regions_detected`, `n_male_regions_detected`,
#'   `n_total_regions_detected`, `autosomal_reference_counts`, `evidence_ok`
#'   (`marker_reads` at least `min_marker_reads_per_sample`) and, if given,
#'   `reported_sex`. `autosomal_reference_counts` is the fragment count on
#'   human chr21 or mouse chr19, a measure of depth (built-in markers only;
#'   `NA` if the chromosome is missing).
#'   The counts behind the signal, one row per sample and marker, are
#'   attached as the attribute `marker_counts` (see [predictSex()]).
#'
#' @examples
#' # A pooled fragment file split into one pseudobulk per donor (needs
#' # bedtools and tabix)
#' if (nzchar(Sys.which("bedtools")) && nzchar(Sys.which("tabix"))) {
#'   atac_dir <- system.file("extdata", "sample_data", "ATAC", package = "seq2sex")
#'   cell_metadata <- read.delim(file.path(atac_dir, "ATAC_cell_metadata.tsv"))
#'   markers <- getSexMarkers(species = "human", modality = "ATAC", genome_build = "hg38")
#'   extractATAC(file.path(atac_dir, "ATAC.fragments.tsv.bgz"), markers,
#'               cell_metadata = cell_metadata)
#' }
#'
#' @export
extractATAC <- function(input,
                        markers,
                        sample_labels = NULL,
                        reported_sex = NULL,
                        cell_metadata = NULL,
                        barcode_labels = NULL,
                        use_assay = NULL,
                        min_marker_reads_per_sample = 50) {
  .checkMinMarkerReads(min_marker_reads_per_sample)
  # Organize cell metadata
  if (is.null(cell_metadata) && (!is.null(barcode_labels) || !is.null(sample_labels))) {
    if (is.null(barcode_labels) || is.null(sample_labels)) {
      stop("Without cell_metadata, both barcode_labels and sample_labels must be ",
           "supplied directly as vectors (one value per cell).", call. = FALSE)
    }
    if (length(barcode_labels) != length(sample_labels)) {
      stop("barcode_labels and sample_labels must be the same length.", call. = FALSE)
    }
    if (!is.null(reported_sex) && length(reported_sex) != length(barcode_labels)) {
      stop("reported_sex must be the same length as barcode_labels/sample_labels.", call. = FALSE)
    }
    cell_metadata <- data.frame(barcode = barcode_labels, sample = sample_labels,
                               stringsAsFactors = FALSE)
    if (!is.null(reported_sex)) cell_metadata$reported_sex <- reported_sex
    barcode_labels <- "barcode"
    sample_labels <- "sample"
    reported_sex <- if ("reported_sex" %in% names(cell_metadata)) "reported_sex" else NULL
  }

  one_reported <- if (is.null(cell_metadata)) reported_sex else NULL
  if (length(one_reported) > 1 && !.isATACMatrixPath(input)) {
    stop("Without cell_metadata the file is one sample, so reported_sex must be one value (", length(one_reported),
         " given). To split a pooled file by sample, give cell_metadata.", call. = FALSE)
  }

  if (.isATACMatrixPath(input)) {
    if (is.null(cell_metadata)) reported_sex <- NULL
    .warnIfUnused(one_reported, "reported_sex", "for a count matrix without cell_metadata")
    return(extractATACMatrix(input, markers, sample_labels = sample_labels, reported_sex = reported_sex,
                             cell_metadata = cell_metadata, barcode_labels = barcode_labels,
                             use_assay = use_assay, min_marker_reads_per_sample = min_marker_reads_per_sample))
  }
  .warnIfUnused(use_assay, "use_assay", "for a fragment, BAM or CRAM file (only for an .h5ad matrix file)")

  if (.isBamPath(input)) {
    if (!is.null(cell_metadata)) {
      stop("A BAM file is counted as one sample. To split a pooled file by donor, give its fragment ",
           "file with cell_metadata.", call. = FALSE)
    }
    return(.withOneReportedSex(.extractATACBam(input, markers, min_marker_reads_per_sample), one_reported))
  }

  if (!is.null(cell_metadata)) {
    return(.extractATACBySample(input, markers, cell_metadata,
                                   barcode_labels, sample_labels, reported_sex,
                                   min_marker_reads_per_sample))
  }

  name <- .sampleNameFromPath(input)
  read_markers <- .withFragmentReference(markers)
  hits <- .fragmentRegionCounts(input, read_markers)
  pb <- .regionCountsFromHits(hits$region, rep(name, nrow(hits)), name, nrow(read_markers), hits$n)
  .withOneReportedSex(.summariseWithReference(pb, read_markers, name, min_marker_reads_per_sample,
                                              attr(hits, "reference_found")), one_reported)
}

# Pooled multi-donor extraction path for extractATAC() ---------------------------
#
# Splits one pooled fragment file into one pseudobulk row per sample.

.extractATACBySample <- function(frag_file,
                                    markers,
                                    cell_metadata,
                                    barcode_labels,
                                    sample_labels,
                                    reported_sex,
                                    min_marker_reads_per_sample) {
  cells <- .atacCellTable(NULL, cell_metadata, sample_labels, reported_sex,
                          barcode_labels = barcode_labels, from_cell_metadata = TRUE)
  sample_levels <- unique(cells$sample)

  read_markers <- .withFragmentReference(markers)
  hits <- .fragmentRegionCounts(frag_file, read_markers)
  row <- match(hits$barcode, cells$cell)
  in_markers <- read_markers$class[hits$region] %in% c("male", "female")
  .checkBarcodeMatch(hits$barcode[in_markers], hits$n[in_markers], row[in_markers], cells$cell, frag_file)

  pb <- .regionCountsFromHits(hits$region, cells$sample[row], sample_levels, nrow(read_markers), hits$n)
  result <- .summariseWithReference(pb, read_markers, sample_levels, min_marker_reads_per_sample, attr(hits, "reference_found"))

  if ("reported_sex" %in% names(cells)) {
    rs <- .collapsePerCellToSample(cells$reported_sex, cells$sample, result$sample)
    result <- .keepMarkerCounts(dplyr::mutate(result, reported_sex = rs), result)
  }
  result
}

# Reference chromosome count ---------------------------
#
# Fragments on a whole small autosome (human chr21, mouse chr19) from the
# same cells, returned as autosomal_reference_counts: a measure of sequencing depth, so
# that marker counts can be compared between samples. Only for the shipped
# human and mouse markers. The reference row ends at 1e9 so that tabix reads
# the whole chromosome.
.withFragmentReference <- function(markers) {
  out <- .withChrXOnlyReference(markers)
  out$end[out$class %in% "reference"] <- 1e9
  out
}

# .summariseATACCounts() on the marker rows, plus an autosomal_reference_counts column
# when the markers include a reference row (NA if the file has no such
# chromosome)
.summariseWithReference <- function(pb, read_markers, sample_names, min_marker_reads_per_sample, reference_found = TRUE) {
  pb <- as.matrix(pb)
  if (ncol(pb) == 0) pb <- matrix(0, nrow(read_markers), length(sample_names))
  is_ref <- read_markers$class %in% "reference"
  result <- .summariseATACCounts(pb[!is_ref, , drop = FALSE], read_markers[!is_ref, , drop = FALSE],
                                 sample_names, min_marker_reads_per_sample)
  if (!any(is_ref)) return(result)
  ref <- if (isTRUE(reference_found)) unname(pb[which(is_ref)[1], ]) else NA_real_
  .keepMarkerCounts(tibble::add_column(result, autosomal_reference_counts = ref, .before = "evidence_ok"), result)
}

# Fragments per barcode and marker region ---------------------------
#
# Returns one row per barcode and marker region with at least one fragment:
# barcode, region (the row of markers) and n (the number of fragments). A
# fragment counts for a region when it overlaps it by at least one base. With
# a tabix index only the marker regions are read; without one the file is
# streamed, and the chromosomes it holds are collected during that same
# read. The marker chromosomes are renamed to the file's naming ("chrX" or
# "X").
.fragmentRegionCounts <- function(frag_file, markers) {
  if (!file.exists(frag_file)) stop("File not found: ", frag_file, call. = FALSE)
  has_index <- file.exists(paste0(frag_file, ".tbi")) || file.exists(paste0(frag_file, ".csi"))
  .requireTools(c("bedtools", if (has_index) "tabix"), "to read an ATAC fragment file")
  # With an index the chromosomes are listed before reading; otherwise the
  # naming is taken from the first fragments and the chromosomes are checked
  # once the file has been read
  chrom <- .fragmentFileChroms(frag_file, markers$chrom, has_index)
  known <- has_index
  is_ref <- markers$class %in% "reference"
  if (known) .checkFragmentChroms(chrom, markers, frag_file)
  ok <- !is.na(chrom)

  bed_file <- tempfile(fileext = ".bed")
  out_file <- tempfile(fileext = ".counts.txt")
  chrom_file <- tempfile(fileext = ".chroms.txt")
  on.exit(unlink(c(bed_file, out_file, chrom_file)), add = TRUE)
  # Whole numbers only: a coordinate written as 1.31e+08 would be misread
  bed <- sprintf("%s\t%.0f\t%.0f\t%d", chrom[ok], markers$start[ok], markers$end[ok], which(ok))
  writeLines(bed, bed_file)

  fetch <- if (has_index) {
    # tabix prints a fragment once for each region it overlaps; the unique
    # lines are kept so that each fragment is counted once per region. The
    # reference chromosome is one region, read on its own without that sort.
    mk_file <- tempfile(fileext = ".bed")
    on.exit(unlink(mk_file), add = TRUE)
    writeLines(bed[!is_ref[ok]], mk_file)
    ref_i <- which(ok & is_ref)
    ref_cmd <- if (length(ref_i)) {
      sprintf(" && tabix %s %s", shQuote(frag_file), shQuote(sprintf("%s:%.0f-%.0f", chrom[ref_i[1]],
                                                                   markers$start[ref_i[1]] + 1, markers$end[ref_i[1]])))
    } else ""
    sprintf("( tabix %s -R %s | LC_ALL=C sort -u%s )", shQuote(frag_file), shQuote(mk_file), ref_cmd)
  } else {
    # The whole file is read once; the name of each new chromosome is written
    # to chrom_file on the way (created empty first, for a file without
    # fragments)
    sprintf(paste0("gzip -cdf %s | awk -F '\\t' -v out=%s ",
                   "'BEGIN { printf \"\" > out } { if (!($1 in seen)) { seen[$1] = 1; print $1 > out } print }'"),
            shQuote(frag_file), shQuote(chrom_file))
  }
  # One line per fragment and overlapping region (the region is the last
  # field), counted per barcode (field 4) and region
  count <- "awk -F '\\t' '{ n[$4 \"\\t\" $NF]++ } END { for (k in n) print k \"\\t\" n[k] }'"
  cmd <- sprintf("%s | bedtools intersect -wa -wb -a stdin -b %s | %s > %s",
                 fetch, shQuote(bed_file), count, shQuote(out_file))
  status <- .runPipeline(cmd)
  if (status != 0 || !file.exists(out_file)) {
    stop("Counting marker fragments failed for ", frag_file, ". ", .FRAG_FILE_HINT, call. = FALSE)
  }
  out <- if (file.info(out_file)$size == 0) {
    data.frame(barcode = character(0), region = integer(0), n = numeric(0))
  } else {
    utils::read.delim(out_file, header = FALSE, col.names = c("barcode", "region", "n"), quote = "",
                      comment.char = "", na.strings = character(0),
                      colClasses = c("character", "integer", "numeric"))
  }
  if (!known && file.exists(chrom_file)) {
    chrom[!chrom %in% readLines(chrom_file, warn = FALSE)] <- NA_character_
    .checkFragmentChroms(chrom, markers, frag_file)
  }
  if (!any(!is_ref[out$region])) {
    warning("No fragments in ", frag_file, " overlap the marker regions. Check that genome_build matches ",
            "the genome the data were aligned to.", call. = FALSE)
  }
  attr(out, "reference_found") <- !any(is_ref) || all(!is.na(chrom[is_ref]))
  out
}

# Stops when none of the marker chromosomes are in a fragment file (or BAM
# file, or ATAC object), and warns when none of the male ones are. chrom: the marker chromosomes as
# named in the file, NA for those not in it.
.checkFragmentChroms <- function(chrom, markers, frag_file) {
  ok <- !is.na(chrom)
  is_ref <- markers$class %in% "reference"
  if (!any(ok & !is_ref)) {
    stop("None of the marker chromosomes (", paste(unique(markers$chrom[!is_ref]), collapse = ", "),
         ") were found in ",
         frag_file, ". Check that genome_build matches the genome the data were aligned to.", call. = FALSE)
  }
  if (!any(ok & markers$class %in% "male")) {
    warning("None of the male marker chromosomes (", paste(unique(markers$chrom[markers$class %in% "male"]),
            collapse = ", "), ") are in ", frag_file, ", so its male-associated signal is zero. If chrY was ",
            "removed from the data, the calls from this file are not reliable: males can look like ",
            "females with little signal.", call. = FALSE)
  }
  invisible(NULL)
}

# Chromosome names of the marker regions as written in a fragment file
# ("chrX" or "X"). With an index, the file's chromosomes are listed by tabix
# and chromosomes not in the file are NA. Without one, only the naming is
# taken from the first fragments (see .fragmentRegionCounts() for the check
# of which chromosomes the file holds).
.fragmentFileChroms <- function(frag_file, chrom, has_index) {
  if (has_index) {
    file_chroms <- suppressWarnings(system2("tabix", c("-l", shQuote(frag_file)), stdout = TRUE, stderr = FALSE))
    if (length(file_chroms) && is.null(attr(file_chroms, "status"))) {
      return(.matchChromNames(chrom, file_chroms))
    }
  }
  con <- gzfile(frag_file, "r")
  on.exit(close(con), add = TRUE)
  first <- readLines(con, n = 1000, warn = FALSE)
  first <- first[!startsWith(first, "#") & nzchar(first)]
  if (!length(first)) return(chrom)
  file_chroms <- sub("\t.*$", "", first)
  plain <- sub("^chr", "", chrom)
  if (any(startsWith(file_chroms, "chr"))) paste0("chr", plain) else plain
}

# Stops when no fragment barcode is in cell_metadata, and warns when few of
# the fragments are. row: each barcode's row in cell_metadata (NA if absent).
.checkBarcodeMatch <- function(barcodes, n, row, meta_barcodes, frag_file) {
  if (!length(barcodes) || sum(n) == 0) return(invisible(NULL))
  matched <- !is.na(row)
  examples <- paste0("e.g. '", barcodes[which.max(n)], "' in the file and '", meta_barcodes[1],
                     "' in cell_metadata")
  if (!any(matched)) {
    stop("None of the barcodes in ", frag_file, " match the barcodes in cell_metadata (", examples,
         "). Check that the barcodes are written the same way in both, including any prefix ",
         "or '-1' suffix.", call. = FALSE)
  }
  share <- sum(n[matched]) / sum(n)
  if (share < .MIN_BARCODE_MATCH_SHARE) {
    warning("Only ", signif(100 * share, 2), "% of the fragments in the marker regions of ", frag_file,
            " come from barcodes in cell_metadata (", examples, "). Check that the barcodes are written ",
            "the same way in both and that cell_metadata lists the cells of this file.", call. = FALSE)
  }
  invisible(NULL)
}

# Shown when a bedtools/tabix step on a fragment file fails.
.FRAG_FILE_HINT <- paste0(
  "Check that the file exists and is a fragment file (tab-separated chrom, start, end, barcode; ",
  "plain text or gzip), and that bedtools (and, for an indexed file, tabix) is installed ",
  "(checkDependencies(\"ATAC\")). ",
  "A large file without a tabix index (.tbi or .csi) can also run out of memory; index it with 'tabix -p bed'."
)

# ATAC from a BAM file ---------------------------
#
# Fragments per marker region. A properly paired read pair is one fragment,
# from the start of the left mate to the end of the right mate; it counts
# when that span overlaps the region, whichever mate lies in it (fragments up
# to 1,000 bp are found). Other reads (single-end, or a pair that is not
# properly paired) count by their own alignment. A pair counts once. Reads
# left out: mapping quality below 10, unmapped (0x4), secondary (0x100),
# duplicate (0x400) and supplementary (0x800).
.extractATACBam <- function(bam_file, markers, min_marker_reads_per_sample) {
  .requireTools("samtools", "to read an ATAC BAM or CRAM file")
  sample_name <- .sampleNameFromPath(bam_file)
  idx <- .samtoolsIdxstats(bam_file)
  bam_chrom <- .matchChromNames(markers$chrom, idx$chrom)
  .checkFragmentChroms(bam_chrom, markers, bam_file)
  n_frags <- vapply(seq_len(nrow(markers)), function(i) {
    if (is.na(bam_chrom[i])) return(0)
    .samtoolsFragmentCount(bam_file, bam_chrom[i], markers$start[i], markers$end[i], .MIN_BAM_MAPPING_QUALITY)
  }, numeric(1))
  read_markers <- .withFragmentReference(markers)
  is_ref <- read_markers$class %in% "reference"
  if (!any(is_ref)) {
    return(.summariseATACCounts(matrix(n_frags, ncol = 1), markers, sample_name, min_marker_reads_per_sample))
  }
  ref_chrom <- .matchChromNames(read_markers$chrom[is_ref][1], idx$chrom)
  ref_n <- if (is.na(ref_chrom)) 0 else .samtoolsChromFragments(bam_file, ref_chrom, .MIN_BAM_MAPPING_QUALITY)
  .summariseWithReference(matrix(c(n_frags, ref_n), ncol = 1), read_markers, sample_name, min_marker_reads_per_sample, reference_found = !is.na(ref_chrom))
}

# Fragments on a whole chromosome of a BAM file, with the same read filters
# as the marker counts: single-end reads, plus one read (the first mate) per
# read pair
.samtoolsChromFragments <- function(bam_file, chrom, min_mapq) {
  count <- function(flags) {
    out <- .runPipeline(sprintf("samtools view -c %s -q %d %s %s", flags, as.integer(min_mapq),
                                shQuote(bam_file), shQuote(chrom)), stdout = TRUE)
    n <- suppressWarnings(as.numeric(trimws(out[1])))
    if (!is.null(attr(out, "status")) || is.na(n)) stop("samtools view failed for ", bam_file, " on ", chrom, ".",
                                                        call. = FALSE)
    n
  }
  count("-F 0xD05") + count("-f 0x41 -F 0xD04")
}

# Read pairs (fragments) overlapping one region (BED start, 0-based, end
# exclusive); see .extractATACBam()
.samtoolsFragmentCount <- function(bam_file, chrom, start, end, min_mapq) {
  region <- sprintf("%s:%.0f-%.0f", chrom, max(1, start + 1 - .MAX_FRAGMENT_LENGTH), end + .MAX_FRAGMENT_LENGTH)
  awk <- paste0(
    "awk -F '\\t' -v s=%.0f -v e=%.0f '",
    "function reflen(c,  L, n, op) { L = 0; while (match(c, /^[0-9]+[MIDNSHP=X]/)) { ",
    "n = substr(c, 1, RLENGTH - 1) + 0; op = substr(c, RLENGTH, 1); if (op ~ /[MDN=X]/) L += n; ",
    "c = substr(c, RLENGTH + 1) } return L < 1 ? 1 : L } ",
    "{ t = $9 < 0 ? -$9 : $9; proper = int($2 / 2) %% 2 == 1 && t > 0; ",
    "if (proper) { fs = ($4 < $8 ? $4 : $8) - 1; fe = fs + t } else { fs = $4 - 1; fe = fs + reflen($6) } ",
    "if (fs < e && fe > s) print $1 }'")
  cmd <- sprintf("samtools view -F 0xD04 -q %d %s %s | %s | LC_ALL=C sort -u | wc -l",
                 as.integer(min_mapq), shQuote(bam_file), shQuote(region), sprintf(awk, start, end))
  out <- .runPipeline(cmd, stdout = TRUE)
  n <- suppressWarnings(as.numeric(trimws(out[1])))
  if (!is.null(attr(out, "status")) || is.na(n)) {
    stop("samtools view failed for ", bam_file, " at ", region, ".", call. = FALSE)
  }
  n
}

# Runs a shell pipeline with bash, failing if any command in it fails. With
# stdout = TRUE returns the output lines (with a "status" attribute on
# failure); otherwise the exit status.
.runPipeline <- function(cmd, stdout = "") {
  script <- tempfile(fileext = ".sh")
  on.exit(unlink(script), add = TRUE)
  writeLines(c("set -o pipefail", cmd), script)
  if (isTRUE(stdout)) {
    suppressWarnings(system2("bash", shQuote(script), stdout = TRUE, stderr = FALSE))
  } else {
    system2("bash", shQuote(script), stdout = stdout)
  }
}
