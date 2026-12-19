#' Extract ATAC signal
#'
#' Counts fragments in the male and female marker regions of an ATAC
#' fragment file. With a tabix index (`.tbi`) only the marker regions are
#' read; without one the file is streamed. Needs `bedtools` and `tabix` on
#' `PATH` (see `checkDependencies()`). For a pooled, multi-donor file, give
#' `cell_metadata` or `barcode_labels`/`replicate_labels` to get one
#' pseudobulk row per replicate.
#'
#' An indexed BAM or CRAM file of aligned ATAC reads can be given instead of
#' a fragment file; it needs `samtools` instead of `bedtools` and `tabix`.
#' Each read pair (or single-end read) counts as one fragment, and reads
#' with mapping quality below 10, unmapped, secondary, supplementary and
#' duplicate-flagged reads are left out. The whole file is one replicate, so
#' a pooled file needs a fragment file and `cell_metadata`.
#'
#' A peak or tile count matrix (a Cell Ranger ATAC matrix folder or `.h5`
#' file, an `.mtx` file, an `.h5ad` file, or a table with one region per row)
#' can also be given; it is read by `extractATACMatrix()`.
#'
#' @param frag_file path to an ATAC fragment file (bgzipped `*.tsv.gz`;
#'   gzip and plain text also work), or to an indexed BAM or CRAM file.
#'   Without `cell_metadata`, the replicate is named after the file with
#'   `.tsv.gz` (or `.bam`/`.cram`) removed.
#' @param markers a markers tibble from
#'   `getSexMarkers(assay = "ATAC", ...)`, with columns `chrom`, `start`,
#'   `end`, `class`.
#' @param cell_metadata optional data frame with one row per cell, for a
#'   **pooled, multi-donor** fragment file; the fragments are split into one
#'   pseudobulk per replicate. Barcodes in the fragment file that are not in
#'   `cell_metadata` are dropped. Not needed if `barcode_labels` and
#'   `replicate_labels` are given as vectors.
#' @param barcode_labels,replicate_labels each a column name in
#'   `cell_metadata`, or a vector with one value per cell. With
#'   `cell_metadata`, a vector must have one value per row of it, and a
#'   `NULL` falls back to the column `"barcode"` or `"replicate"`. Without
#'   `cell_metadata`, both must be given as vectors of the same length.
#'   Barcodes must be unique.
#' @param reported_sex optional reported sex per cell, in the same
#'   column-name-or-vector form as `barcode_labels`. Reduced to one value per
#'   replicate (the first one seen) and returned as a `reported_sex` column.
#'   If `NULL`, a `"reported_sex"` column in `cell_metadata` is used if there
#'   is one. Ignored, with a warning, for a single-donor file: give it to
#'   `predictSex()` instead.
#' @param min_total_signal minimum number of fragments in all marker regions
#'   combined for a replicate to be called. Default 50: with pseudocount 1, a
#'   single male fragment would give an `"M"` call, and with few fragments
#'   calls are ambiguous by sampling alone.
#' @param min_markers_in_replicate minimum number of marker regions (male
#'   and female combined) with at least one fragment. Default 1.
#'
#' @return a tibble with one row per replicate and columns `replicate`,
#'   `male_signal`, `female_signal` (fragment counts), `total_signal`,
#'   `n_female_regions_detected`, `n_male_regions_detected`,
#'   `n_total_regions_detected`, `evidence_ok` (both minimums met) and, if a
#'   reported sex was resolved, `reported_sex`.
#'
#' @export
extractATAC <- function(frag_file, 
                        markers, 
                        cell_metadata = NULL,
                        barcode_labels = NULL,
                        replicate_labels = NULL,
                        reported_sex = NULL,
                        min_total_signal = 50,
                        min_markers_in_replicate = 1) {
  # Organize cell metadata
  if (is.null(cell_metadata) && (!is.null(barcode_labels) || !is.null(replicate_labels))) {
    if (is.null(barcode_labels) || is.null(replicate_labels)) {
      stop("Without cell_metadata, both barcode_labels and replicate_labels must be ",
           "supplied directly as vectors (one value per cell).", call. = FALSE)
    }
    if (length(barcode_labels) != length(replicate_labels)) {
      stop("barcode_labels and replicate_labels must be the same length.", call. = FALSE)
    }
    if (!is.null(reported_sex) && length(reported_sex) != length(barcode_labels)) {
      stop("reported_sex must be the same length as barcode_labels/replicate_labels.", call. = FALSE)
    }
    cell_metadata <- data.frame(barcode = barcode_labels, replicate = replicate_labels,
                               stringsAsFactors = FALSE)
    if (!is.null(reported_sex)) cell_metadata$reported_sex <- reported_sex
    barcode_labels <- "barcode"
    replicate_labels <- "replicate"
    reported_sex <- if ("reported_sex" %in% names(cell_metadata)) "reported_sex" else NULL
  }

  if (is.null(cell_metadata)) {
    .warnIfUnused(reported_sex, "reported_sex",
                  "in extractATAC() without cell_metadata; give it to predictSex() instead")
  }

  if (.isATACMatrixPath(frag_file)) {
    if (is.null(cell_metadata)) reported_sex <- NULL
    return(extractATACMatrix(frag_file, markers, replicate_labels = replicate_labels, reported_sex = reported_sex,
                             cell_metadata = cell_metadata, barcode_labels = barcode_labels,
                             min_total_signal = min_total_signal, min_markers_in_replicate = min_markers_in_replicate))
  }

  if (.isBamPath(frag_file)) {
    if (!is.null(cell_metadata)) {
      stop("A BAM file is counted as one replicate. To split a pooled file by donor, give its fragment ",
           "file with cell_metadata.", call. = FALSE)
    }
    return(.extractATACBam(frag_file, markers, min_total_signal, min_markers_in_replicate))
  }

  checkDependencies("ATAC")

  if (!is.null(cell_metadata)) {
    return(.extractATACByReplicate(frag_file, markers, cell_metadata,
                                   barcode_labels, replicate_labels, reported_sex,
                                   min_total_signal, min_markers_in_replicate))
  }

  replicate_name <- sub("\\.tsv\\.gz$", "", basename(frag_file))
  
  bed_file <- tempfile(fileext = ".bed")
  on.exit(unlink(bed_file), add = TRUE)
  utils::write.table(markers[, c("chrom", "start", "end", "class")], bed_file,
                     sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  
  counts_file <- tempfile(fileext = ".counts.txt")
  on.exit(unlink(counts_file), add = TRUE)
  
  has_index <- file.exists(paste0(frag_file, ".tbi"))
  if (has_index) {
    cmd <- sprintf(
      "tabix %s -R %s | bedtools coverage -counts -a %s -b - > %s",
      shQuote(frag_file), shQuote(bed_file), shQuote(bed_file), shQuote(counts_file)
    )
  } else {
    # No index: keep only fragments that touch a marker region before counting. bedtools coverage holds -b in
    # memory, so a whole multi-GB file ran out of memory (HuBMAP, files > ~1 GB at 32 GB RAM); intersect -u
    # streams -a and holds only the small marker BED
    cmd <- sprintf(
      "gzip -cdf %s | bedtools intersect -u -a stdin -b %s | bedtools coverage -counts -a %s -b - > %s",
      shQuote(frag_file), shQuote(bed_file), shQuote(bed_file), shQuote(counts_file)
    )
  }
  
  status <- system(cmd)
  if (status != 0 || !file.exists(counts_file)) {
    stop("Counting marker fragments failed for ", frag_file, ". ", .FRAG_FILE_HINT, call. = FALSE)
  }
  
  # The marker BED's class column passes through bedtools coverage, so class
  # comes from the file, not the chromosome name (markers need not be on X/Y)
  counts <- utils::read.delim(counts_file, header = FALSE,
                              col.names = c("chrom", "start", "end", "class", "n_frags"))
  
  .summariseATAC(counts, replicate_name, min_total_signal, min_markers_in_replicate)
}

# Pooled multi-donor extraction path for extractATAC() ---------------------------
#
# Splits one pooled fragment file into one pseudobulk row per replicate.

.extractATACByReplicate <- function(frag_file,
                                    markers,
                                    cell_metadata,
                                    barcode_labels,
                                    replicate_labels,
                                    reported_sex,
                                    min_total_signal,
                                    min_markers_in_replicate) {
  barcodes <- .resolveCellMetadataColumn(cell_metadata, barcode_labels, "barcode",
                                        "barcode_labels", required = TRUE)
  replicates <- .resolveCellMetadataColumn(cell_metadata, replicate_labels, "replicate",
                                          "replicate_labels", required = TRUE)
  reported <- .resolveCellMetadataColumn(cell_metadata, reported_sex, "reported_sex",
                                         "reported_sex", required = FALSE)

  if (anyDuplicated(barcodes)) {
    stop("barcode values must be unique: each barcode should identify one cell.", call. = FALSE)
  }

  cell_map <- data.frame(barcode = barcodes, replicate = replicates, stringsAsFactors = FALSE)
  if (!is.null(reported)) {
    cell_map$reported_sex <- as.character(reported)
  }

  bed_file <- tempfile(fileext = ".bed")
  on.exit(unlink(bed_file), add = TRUE)
  utils::write.table(markers[, c("chrom", "start", "end", "class")], bed_file,
                     sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

  has_index <- file.exists(paste0(frag_file, ".tbi"))
  frags_file <- tempfile(fileext = ".frags.bed")
  on.exit(unlink(frags_file), add = TRUE)
  fetch_tool <- if (has_index) "tabix" else "gzip/bedtools intersect"
  fetch_cmd <- if (has_index) {
    sprintf("tabix %s -R %s > %s", shQuote(frag_file), shQuote(bed_file), shQuote(frags_file))
  } else {
    # no index: keep only fragments touching a marker region (streamed), rather than copying the whole file to tmp
    sprintf("gzip -cdf %s | bedtools intersect -u -a stdin -b %s > %s",
            shQuote(frag_file), shQuote(bed_file), shQuote(frags_file))
  }
  if (system(fetch_cmd) != 0) {
    stop("Reading fragments (", fetch_tool, ") failed for ", frag_file, ". ", .FRAG_FILE_HINT, call. = FALSE)
  }

  intersect_file <- tempfile(fileext = ".intersect.txt")
  on.exit(unlink(intersect_file), add = TRUE)
  intersect_cmd <- sprintf(
    "bedtools intersect -wa -wb -a %s -b %s > %s",
    shQuote(frags_file), shQuote(bed_file), shQuote(intersect_file)
  )
  if (system(intersect_cmd) != 0) {
    stop("Matching fragments to marker regions (bedtools intersect) failed for ", frag_file, ". ",
         .FRAG_FILE_HINT, call. = FALSE)
  }

  replicate_levels <- unique(cell_map$replicate)

  if (file.info(intersect_file)$size == 0) {
    # No overlaps at all: every replicate still gets a row with zero signal,
    # as a single-replicate file would
    hits <- data.frame(barcode = character(0), region_id = character(0),
                       class = character(0), stringsAsFactors = FALSE)
  } else {
    raw <- utils::read.delim(intersect_file, header = FALSE, colClasses = "character")
    n_cols <- ncol(raw)
    hits <- data.frame(
      barcode = raw[[4]],
      region_id = paste0(raw[[n_cols - 3]], ":", raw[[n_cols - 2]], "-", raw[[n_cols - 1]]),
      class = raw[[n_cols]],
      stringsAsFactors = FALSE
    )
  }

  # Inner join: barcodes missing from cell_metadata (e.g. cells that failed
  # QC) are dropped
  hits <- merge(hits, cell_map[, c("barcode", "replicate")], by = "barcode")

  result <- .summariseATACByReplicate(hits, replicate_levels, min_total_signal,
                                      min_markers_in_replicate)

  if (!is.null(reported)) {
    result$reported_sex <- .collapsePerCellToReplicate(
      cell_map$reported_sex, cell_map$replicate, result$replicate
    )
  }

  result
}

# Shown when a bedtools/tabix step on a fragment file fails.
.FRAG_FILE_HINT <- paste0(
  "Check that the file exists and is a fragment file (tab-separated chrom, start, end, barcode; ",
  "plain text or gzip), that its chromosome names match genome_build (e.g. 'chr1' for hg38), and ",
  "that bedtools and tabix are installed (checkDependencies(\"ATAC\")). A large file without a ",
  "tabix index (.tbi) can also run out of memory; index it with 'tabix -p bed'."
)

# ATAC from a BAM file ---------------------------
#
# Fragments per marker region: first mates of read pairs, plus single-end
# reads (flags left out: unmapped 0x4, second mate 0x80, secondary 0x100,
# duplicate 0x400, supplementary 0x800).
.extractATACBam <- function(bam_file, markers, min_total_signal, min_markers_in_replicate, min_mapq = 10) {
  checkDependencies("WGS") # samtools
  if (!file.exists(bam_file)) stop("File not found: ", bam_file, call. = FALSE)
  replicate_name <- tools::file_path_sans_ext(basename(bam_file))
  idx <- .samtoolsIdxstats(bam_file)
  bam_chrom <- .matchChromNames(markers$chrom, idx$chrom)
  if (all(is.na(bam_chrom))) {
    stop("None of the marker chromosomes (", paste(unique(markers$chrom), collapse = ", "), ") were found in ",
         bam_file, ". Check that genome_build matches the genome this file was aligned to.", call. = FALSE)
  }
  n_frags <- vapply(seq_len(nrow(markers)), function(i) {
    if (is.na(bam_chrom[i])) return(0)
    .samtoolsCount(bam_file, bam_chrom[i], markers$start[i], markers$end[i], min_mapq, flags = "0xD84")
  }, numeric(1))
  counts <- data.frame(chrom = markers$chrom, start = markers$start, end = markers$end,
                       class = markers$class, n_frags = n_frags)
  .summariseATAC(counts, replicate_name, min_total_signal, min_markers_in_replicate)
}

