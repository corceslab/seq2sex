#' Extract ATAC data
#'
#' Extract male-associated/female-associated signal from an ATAC fragment file.
#'
#' @param frag_file path to a bgzipped ATAC fragment file (`*.tsv.gz`).
#' @param markers a markers tibble from
#'   `getSexMarkers(assay = "ATAC", ...)`, with columns `chrom`, `start`,
#'   `end`, `class`.
#' @param sample_name sample identifier for the output; defaults to
#'   `frag_file`'s basename with `.tsv.gz` stripped (matches the original
#'   script's prefix convention). Must be `NULL` when `cell_metadata` is
#'   supplied -- see below.
#' @param cell_metadata optional data frame for a **pooled, multi-donor**
#'   fragment file (e.g. a `cellranger-atac aggr`-aggregated file, as
#'   CellxGene ATAC datasets typically are) -- splits that one file's
#'   fragments into one pseudobulked row per donor/replicate, mirroring
#'   `extractRNA()`'s `replicate_labels` pseudobulking for a single-cell
#'   object. Required columns:
#'   \itemize{
#'     \item `barcode`: cell barcode, exactly as it appears in the fragment
#'     file's own barcode column.
#'     \item `replicate_label`: which output row (donor, sample, etc.)
#'     that barcode belongs to.
#'   }
#'   Optional column:
#'   \itemize{
#'     \item `reported_sex`: a known/reported sex per barcode, collapsed to
#'     one value per `replicate_label` (first value seen) and returned as
#'     a `reported_sex` column. `predictSex()` picks this up automatically
#'     to compute `sex_mismatch`, the same as passing `reported_sex` to it
#'     directly.
#'   }
#'   Barcodes present in the fragment file but absent from `cell_metadata`
#'   (e.g. cells that didn't pass QC) are silently dropped, not counted
#'   toward any replicate. Every `replicate_label` in `cell_metadata`
#'   appears in the output, even one with zero overlapping fragments.
#' @param min_total_signal minimum total fragments across all female+male
#'   regions combined to trust a score (depth gate). Default 0 (off) -- the
#'   right value depends on your typical per-sample depth and region sizes.
#' @param min_female_regions_detected,min_male_regions_detected minimum number
#'   of individual female/male regions (out of however many are in `markers`)
#'   with nonzero coverage to trust a score. Defaults: 1 and 1. These two are
#'   OR'd together, not AND'd -- a confident single-sex sample correctly
#'   shows zero on the other class's regions, so requiring both would
#'   penalize exactly the samples with the clearest signal. `min_total_signal`
#'   is the one gate applied unconditionally.
#'
#' @return Without `cell_metadata`: a one-row tibble. With `cell_metadata`:
#'   one row per unique `replicate_label`. Columns: `sample`, `male_signal`,
#'   `female_signal` (summed fragment counts), `total_signal`,
#'   `n_female_regions_detected`, `n_male_regions_detected`, `evidence_ok`,
#'   and (with `cell_metadata`, if it has a `reported_sex` column)
#'   `reported_sex`.
#'
#' @export
extractATAC <- function(frag_file, 
                        markers, 
                        sample_name = NULL,
                        cell_metadata = NULL,
                        min_total_signal = 0,
                        min_female_regions_detected = 1,
                        min_male_regions_detected = 1) {
  if (!is.null(cell_metadata) && !is.null(sample_name)) {
    stop("sample_name and cell_metadata can't both be supplied -- cell_metadata ",
         "produces one output row per replicate_label, so there's no single ",
         "sample name to assign.", call. = FALSE)
  }

  checkDependencies("ATAC")

  if (!is.null(cell_metadata)) {
    return(.extractATACByReplicate(frag_file, markers, cell_metadata,
                                   min_total_signal, min_female_regions_detected,
                                   min_male_regions_detected))
  }

  if (is.null(sample_name)) {
    sample_name <- sub("\\.tsv\\.gz$", "", basename(frag_file))
  }
  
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
  # chrX/chrY. (This also fixes a real bug: class was previously written out
  # of the bed file and silently re-derived from chrom name afterward, which
  # only happened to work because every shipped human/mouse ATAC marker is
  # on chrX/chrY.)
  counts <- utils::read.delim(counts_file, header = FALSE,
                              col.names = c("chrom", "start", "end", "class", "n_frags"))
  
  .summariseATAC(counts, sample_name, min_total_signal,
                 min_female_regions_detected, min_male_regions_detected)
}

# Pooled multi-donor extraction path for extractATAC() ---------------------------
#
# Splits one aggregated fragment file into one pseudobulked row per
# cell_metadata$replicate_label, instead of collapsing the whole file into
# one row. Uses bedtools intersect (not coverage) so each fragment's own
# barcode survives alongside which marker region/class it hit, which is
# what coverage's per-region-only counting throws away.

.extractATACByReplicate <- function(frag_file,
                                    markers,
                                    cell_metadata,
                                    min_total_signal,
                                    min_female_regions_detected,
                                    min_male_regions_detected) {
  required_cols <- c("barcode", "replicate_label")
  missing_cols <- setdiff(required_cols, names(cell_metadata))
  if (length(missing_cols) > 0) {
    stop("cell_metadata is missing required column(s): ", paste(missing_cols, collapse = ", "),
         ". Expected at least 'barcode' and 'replicate_label' (and, optionally, ",
         "'reported_sex').", call. = FALSE)
  }
  if (anyDuplicated(cell_metadata$barcode)) {
    stop("cell_metadata$barcode has duplicate values -- each barcode should ",
         "identify exactly one cell.", call. = FALSE)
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

  replicate_labels <- unique(cell_metadata$replicate_label)

  if (file.info(intersect_file)$size == 0) {
    # No fragments overlapped any marker region for any barcode -- every
    # replicate still gets a row (zero signal / insufficient_evidence),
    # matching how a single-sample file with zero overlaps behaves.
    hits <- data.frame(barcode = character(0), region_id = character(0),
                       class = character(0), stringsAsFactors = FALSE)
  } else {
    raw <- utils::read.delim(intersect_file, header = FALSE, colClasses = "character")
    n_cols <- ncol(raw)
    # -b (the markers bed) always contributes its columns last, and it has
    # exactly 4 (chrom, start, end, class) -- so the last 4 columns here are
    # the marker's, regardless of whether the fragment file itself has 4
    # columns (chrom/start/end/barcode) or 5 (with a duplicate-count column
    # -- the standard 10x fragment format). Barcode is column 4 of the
    # fragment side either way, by convention.
    hits <- data.frame(
      barcode = raw[[4]],
      region_id = paste0(raw[[n_cols - 3]], ":", raw[[n_cols - 2]], "-", raw[[n_cols - 1]]),
      class = raw[[n_cols]],
      stringsAsFactors = FALSE
    )
  }

  # Barcodes in the fragment file but absent from cell_metadata (e.g. cells
  # that didn't pass QC) are silently dropped here via the inner join.
  hits <- merge(hits, cell_metadata[, c("barcode", "replicate_label")], by = "barcode")

  result <- .summariseATACByReplicate(hits, replicate_labels, min_total_signal,
                                      min_female_regions_detected, min_male_regions_detected)

  if ("reported_sex" %in% names(cell_metadata)) {
    # as.character() first: if reported_sex came in as a factor (common
    # when read from a .h5ad's categorical obs columns), tapply()'s
    # internal simplification silently collapses it to its underlying
    # integer codes rather than its actual labels -- forcing character
    # up front keeps the real "M"/"F" values intact.
    rs <- tapply(as.character(cell_metadata$reported_sex), cell_metadata$replicate_label, function(x) x[1])
    result$reported_sex <- unname(rs[result$sample])
  }

  result
}
