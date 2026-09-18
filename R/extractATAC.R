#' Extract ATAC data
#'
#' Extract male-associated/female-associated signal from an ATAC fragment file.
#'
#' @param frag_file path to a bgzipped ATAC fragment file (`*.tsv.gz`).
#' @param markers a markers tibble from
#'   `getSexMarkers(assay = "ATAC", ...)`, with columns `chrom`, `start`,
#'   `end`, `class`.
#' @param cell_metadata optional data frame for a **pooled, multi-donor**
#'   fragment file (e.g. a `cellranger-atac aggr`-aggregated file, as
#'   CellxGene ATAC datasets typically are) -- splits that one file's
#'   fragments into one pseudobulked row per donor/replicate. Can be left `NULL` 
#'   if `barcode_labels`/`replicate_labels` are supplied directly as vectors
#'   instead (see below)
#' @param barcode_labels,replicate_labels each either a column name (a
#'   single string) in `cell_metadata`, or a vector (one value per
#'   row/cell) supplied directly. If `cell_metadata` is supplied, the
#'   vector form must be the same length as `cell_metadata`. If
#'   `cell_metadata` is *not* supplied, both must be given directly as
#'   vectors (the same length as each other). Left `NULL` with `cell_metadata` 
#'   supplied, each falls back to column names `"barcode"`/`"replicate"` in 
#'   `cell_metadata`.
#' @param reported_sex optional, same column-name-or-vector form as
#'   `barcode_labels`/`replicate_labels` above, but not required -- a
#'   known/reported sex per cell, collapsed to one value per replicate
#'   (first value seen) and returned as a `reported_sex` column. If `cell_metadata`
#'   is supplied, left `NULL` falls back to a column named `"reported_sex"`. 
#' @param min_total_signal minimum total fragments across all female+male
#'   regions combined to trust a score (depth gate). Default 0 (off) -- the
#'   right value depends on your typical per-replicate depth and region sizes.
#' @param min_female_markers_in_dataset,min_male_markers_in_dataset minimum
#'   number of individual female or male regions (out of however many are in
#'   `markers`) detected (nonzero coverage) in a given replicate to trust its
#'   score -- these two are OR'd together, not AND'd (a confident single-sex
#'   replicate correctly shows nothing on the other class's regions).
#'   Defaults: 1 and 1. Shares its name with `extractRNA()`'s analogous
#'   dataset-wide gene-presence check, though the two aren't computed the
#'   same way (per-replicate detection here vs. dataset-wide presence there).
#' @param min_markers_in_replicate minimum number of regions (male- and
#'   female-associated combined, not split by class) detected in a given
#'   replicate to trust its score. Default 0 (off) -- the RNA-seq analogue,
#'   `extractRNA()`'s own `min_markers_in_replicate`, defaults to 1.
#'
#' @return One row per unique replicate.
#'   Columns: `replicate`, `male_signal`, `female_signal` (summed fragment
#'   counts), `total_signal`, `n_female_regions_detected`,
#'   `n_male_regions_detected`, `n_total_regions_detected`, `evidence_ok`,
#'   and (if a `reported_sex` is resolved) `reported_sex`.
#'
#' @export
extractATAC <- function(frag_file, 
                        markers, 
                        cell_metadata = NULL,
                        barcode_labels = NULL,
                        replicate_labels = NULL,
                        reported_sex = NULL,
                        min_total_signal = 0,
                        min_female_markers_in_dataset = 1,
                        min_male_markers_in_dataset = 1,
                        min_markers_in_replicate = 0) {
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
                  "in extractATAC() when cell_metadata is not supplied -- pass it to predictSex() instead")
  }

  checkDependencies("ATAC")

  if (!is.null(cell_metadata)) {
    return(.extractATACByReplicate(frag_file, markers, cell_metadata,
                                   barcode_labels, replicate_labels, reported_sex,
                                   min_total_signal, min_female_markers_in_dataset,
                                   min_male_markers_in_dataset, min_markers_in_replicate))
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
    cmd <- sprintf(
      "cat %s | bedtools coverage -counts -a %s -b - > %s",
      shQuote(frag_file), shQuote(bed_file), shQuote(counts_file)
    )
  }
  
  status <- system(cmd)
  if (status != 0 || !file.exists(counts_file)) {
    stop("bedtools/tabix command failed for ", frag_file, call. = FALSE)
  }
  
  # bed_file's 4th column (class) passes straight through bedtools coverage's
  # -a passthrough, so class is read directly here rather than re-inferred
  # from chrom name -- markers on any chromosome work, not just literal
  # chrX/chrY
  counts <- utils::read.delim(counts_file, header = FALSE,
                              col.names = c("chrom", "start", "end", "class", "n_frags"))
  
  .summariseATAC(counts, replicate_name, min_total_signal,
                 min_female_markers_in_dataset, min_male_markers_in_dataset,
                 min_markers_in_replicate)
}

# Pooled multi-donor extraction path for extractATAC() ---------------------------
#
# Splits one aggregated fragment file into one pseudobulked row per
# replicate

.extractATACByReplicate <- function(frag_file,
                                    markers,
                                    cell_metadata,
                                    barcode_labels,
                                    replicate_labels,
                                    reported_sex,
                                    min_total_signal,
                                    min_female_markers_in_dataset,
                                    min_male_markers_in_dataset,
                                    min_markers_in_replicate) {
  barcodes <- .resolveCellMetadataColumn(cell_metadata, barcode_labels, "barcode",
                                        "barcode_labels", required = TRUE)
  replicates <- .resolveCellMetadataColumn(cell_metadata, replicate_labels, "replicate",
                                          "replicate_labels", required = TRUE)
  reported <- .resolveCellMetadataColumn(cell_metadata, reported_sex, "reported_sex",
                                         "reported_sex", required = FALSE)

  if (anyDuplicated(barcodes)) {
    stop("barcode values must be unique -- each barcode should identify exactly ",
         "one cell.", call. = FALSE)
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
  fetch_tool <- if (has_index) "tabix" else "cat"
  fetch_cmd <- if (has_index) {
    sprintf("tabix %s -R %s > %s", shQuote(frag_file), shQuote(bed_file), shQuote(frags_file))
  } else {
    sprintf("cat %s > %s", shQuote(frag_file), shQuote(frags_file))
  }
  if (system(fetch_cmd) != 0) {
    stop(fetch_tool, " command failed for ", frag_file, call. = FALSE)
  }

  intersect_file <- tempfile(fileext = ".intersect.txt")
  on.exit(unlink(intersect_file), add = TRUE)
  intersect_cmd <- sprintf(
    "bedtools intersect -wa -wb -a %s -b %s > %s",
    shQuote(frags_file), shQuote(bed_file), shQuote(intersect_file)
  )
  if (system(intersect_cmd) != 0) {
    stop("bedtools intersect command failed for ", frag_file, call. = FALSE)
  }

  replicate_levels <- unique(cell_map$replicate)

  if (file.info(intersect_file)$size == 0) {
    # No fragments overlapped any marker region for any barcode -- every
    # replicate still gets a row (zero signal / insufficient_evidence),
    # matching how a single-replicate file with zero overlaps behaves.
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

  # Barcodes in the fragment file but absent from cell_map (e.g. cells
  # that didn't pass QC) are silently dropped here via the inner join.
  hits <- merge(hits, cell_map[, c("barcode", "replicate")], by = "barcode")

  result <- .summariseATACByReplicate(hits, replicate_levels, min_total_signal,
                                      min_female_markers_in_dataset, min_male_markers_in_dataset,
                                      min_markers_in_replicate)

  if (!is.null(reported)) {
    result$reported_sex <- .collapsePerCellToReplicate(
      cell_map$reported_sex, cell_map$replicate, result$replicate
    )
  }

  result
}
