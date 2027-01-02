# ---------------------------------------------------------------------------
# Validation, resolution, and warning helpers
# ---------------------------------------------------------------------------

# Check whether an object has a given metadata column ---------------------------
#
# Seurat/SingleCellExperiment metadata, or a data frame's columns. FALSE for
# anything else, including a plain matrix.

.hasMetadataColumn <- function(object, col) {
  if (methods::is(object, "Seurat")) {
    col %in% colnames(object[[]])
  } else if (methods::is(object, "SummarizedExperiment")) {
    col %in% colnames(SummarizedExperiment::colData(object))
  } else if (is.data.frame(object)) {
    col %in% names(object)
  } else {
    FALSE
  }
}

# Resolve a metadata-column-name-or-vector argument ---------------------------
#
# If col_or_vec is a single string naming a metadata column of object,
# returns that column; otherwise returns col_or_vec unchanged.

.resolveMetadataColumn <- function(object, col_or_vec) {
  if (is.character(col_or_vec) && length(col_or_vec) == 1 && .hasMetadataColumn(object, col_or_vec)) {
    if (methods::is(object, "Seurat")) {
      object[[]][[col_or_vec]]
    } else if (methods::is(object, "SummarizedExperiment")) {
      SummarizedExperiment::colData(object)[[col_or_vec]]
    } else {
      object[[col_or_vec]]
    }
  } else {
    col_or_vec
  }
}

# Resolve a cell_metadata column-or-vector argument ---------------------------
#
# For extractATAC()'s barcode_labels, sample_labels and reported_sex:
#   - NULL: the column default_col, if present (an error if required).
#   - a single string naming a column: that column.
#   - otherwise a vector with nrow(cell_metadata) values.

.resolveCellMetadataColumn <- function(cell_metadata, labels, default_col, param_name, required) {
  n <- nrow(cell_metadata)

  if (is.null(labels)) {
    if (default_col %in% names(cell_metadata)) {
      return(cell_metadata[[default_col]])
    }
    if (required) {
      stop("cell_metadata has no '", default_col, "' column, and no explicit ",
           param_name, " was given. Add the column, or give ", param_name, ".", call. = FALSE)
    }
    return(NULL)
  }

  if (is.character(labels) && length(labels) == 1 && labels %in% names(cell_metadata)) {
    return(cell_metadata[[labels]])
  }

  if (length(labels) != n) {
    stop(param_name, " must be either a column name in cell_metadata, or a vector the ",
         "same length as cell_metadata (", n, " row(s)); got length ", length(labels),
         ". If you meant a column name, the columns are: ",
         paste(names(cell_metadata), collapse = ", "), call. = FALSE)
  }
  labels
}

# Collapse a per-cell vector to one value per sample ---------------------------
#
# For reported sex. Each sample takes the first recognized value among its
# cells (M, F or mixed, see .standardizeReportedSex()), in the order of
# sample_order; a sample with no recognized value keeps its first value (so
# it counts as missing). A sample whose cells are reported as more than one
# sex is "mixed". Either way, a warning names the samples whose cells do not
# all give the same value: cells of both sexes, or cells with and cells
# without a recognized sex.

.collapsePerCellToSample <- function(per_cell_values, per_cell_reps, sample_order) {
  reps <- factor(per_cell_reps)
  values <- as.character(per_cell_values)
  std <- .standardizeReportedSex(values)
  per_sample <- tapply(seq_along(values), reps, function(i) {
    ok <- i[!is.na(std[i])]
    values[if (length(ok)) ok[1] else i[1]]
  })
  per_sample <- stats::setNames(as.character(per_sample), names(per_sample))
  n_sexes <- tapply(std, reps, function(x) length(unique(x[!is.na(x)])))
  n_missing <- tapply(std, reps, function(x) sum(is.na(x)))
  n_cells <- tapply(std, reps, length)
  several <- names(n_sexes)[!is.na(n_sexes) & n_sexes > 1]
  partial <- names(n_sexes)[!is.na(n_sexes) & n_sexes == 1 & n_missing > 0]
  if (length(several) > 0) {
    per_sample[several] <- "mixed"
    warning(length(several), " sample(s) have cells reported as more than one sex (e.g. '", several[1],
            "'); their reported sex is set to 'mixed'.", call. = FALSE)
  }
  if (length(partial) > 0) {
    warning(length(partial), " sample(s) have cells with a reported sex and cells without one (e.g. '", partial[1],
            "': ", n_missing[[partial[1]]], " of ", n_cells[[partial[1]]], " cells without); the reported sex of ",
            "the other cells is used.", call. = FALSE)
  }
  unname(per_sample[sample_order])
}

# Standardize a reported_sex vector to "M"/"F"/"mixed"/NA ---------------------------
#
# Whole values are matched, ignoring case and surrounding spaces: "m",
# "male", "males", "man", "men", "boy", "boys" give M; "f", "female",
# "females", "woman", "women", "girl", "girls" give F. Anything else
# ("unknown", "missing", "multiple", blank, NA) becomes NA, so it counts as
# missing rather than as a different sex.
#
# "mixed": a sample known to hold cells of both sexes, e.g. a pool
# of male and female donors (also "mix", "both", "ambiguous", "pooled mixed",
# "mixed sex", "M/F", "M+F", "male and female", ...).
# "mixed" is never used for calibration; its expected call is "ambiguous".

.MIXED_REPORTED_SEX <- paste0("^(mixed|mix|both|ambiguous|pooled[ _-]?mixed|mixed[ _-]?sex(es)?|",
                              "m ?[/+&] ?f|f ?[/+&] ?m|",
                              "males? ?(and|&|[+]|/) ?females?|females? ?(and|&|[+]|/) ?males?)$")
.MALE_REPORTED_SEX <- c("m", "male", "males", "man", "men", "boy", "boys")
.FEMALE_REPORTED_SEX <- c("f", "female", "females", "woman", "women", "girl", "girls")

.standardizeReportedSex <- function(reported_sex) {
  x <- tolower(trimws(as.character(reported_sex)))
  std <- rep(NA_character_, length(x))
  std[x %in% .MALE_REPORTED_SEX] <- "M"
  std[x %in% .FEMALE_REPORTED_SEX] <- "F"
  std[!is.na(x) & grepl(.MIXED_REPORTED_SEX, x)] <- "mixed"
  std
}

# Warn when a supplied parameter won't actually be used ---------------------------
#
# Warns only when value is not NULL, i.e. the caller supplied it.

.warnIfUnused <- function(value, param_name, reason) {
  if (!is.null(value)) {
    warning("Input provided to parameter '", param_name, "' is not used ", reason, ".", call. = FALSE)
  }
  invisible(NULL)
}


# Evidence for a call: reads in the sex markers ---------------------------
#
# A sample is called only with at least this many reads (fragments for
# ATAC) in the sex markers, male and female together. Defaults chosen by
# downsampling samples of known sex: the fewest reads at which calls stop
# becoming ambiguous by chance (ATAC needs more than RNA because its
# pseudocount is one fragment; WGS more because ~3% of a female's chrX+chrY
# reads map to chrY). The extractor functions show these values as literal
# defaults in their signatures, so that the help pages stay readable; a test
# checks that the two agree.
.DEFAULT_MIN_MARKER_READS_PER_SAMPLE <- c(RNA = 20, ATAC = 50, WGS = 500)

# Default ratio thresholds for the built-in markers on raw counts: a sample
# is "M" if ratio > male, "F" if ratio <= female (see predictSex()). Used by
# predictSex(), classifySex() and the plotting functions.
.DEFAULT_THRESHOLDS <- list(
  RNA  = c(male = 2,   female = 0.1),
  ATAC = c(male = 0.5, female = 0.1),
  WGS  = c(male = 0.5, female = 0.2)
)

# Mapping quality below which a read is not counted (BAM files)
.MIN_BAM_MAPPING_QUALITY <- 10

# Longest ATAC fragment counted from a BAM file (bp): read pairs this far
# outside a marker region are still read, so that a fragment overlapping the
# region from outside is found
.MAX_FRAGMENT_LENGTH <- 1000

# Pooled ATAC fragment files: warn when fewer than this share of the marker
# fragments come from barcodes in cell_metadata
.MIN_BARCODE_MATCH_SHARE <- 0.1

.checkMinMarkerReads <- function(x) {
  if (!(is.numeric(x) && length(x) == 1 && !is.na(x) && x >= 0)) {
    stop("min_marker_reads_per_sample must be a single number, 0 or more.", call. = FALSE)
  }
  invisible(x)
}
