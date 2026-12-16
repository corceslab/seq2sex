# ---------------------------------------------------------------------------
# Validation, resolution, and warning helpers
# ---------------------------------------------------------------------------

# Check whether an object has a given metadata column ---------------------------
#
# TRUE for Seurat/SingleCellExperiment metadata, or a plain data.frame's
# own columns (used by extractATAC()'s cell_metadata path). FALSE
# otherwise -- including for a plain matrix, which has no column metadata
# to check.

.hasMetadataColumn <- function(object, col) {
  if (methods::is(object, "Seurat")) {
    col %in% colnames(object[[]])
  } else if (methods::is(object, "SingleCellExperiment")) {
    col %in% colnames(SummarizedExperiment::colData(object))
  } else if (is.data.frame(object)) {
    col %in% names(object)
  } else {
    FALSE
  }
}

# Resolve a metadata-column-name-or-vector argument ---------------------------
#
# If col_or_vec is a single string naming a real column on object
# (Seurat/SCE meta.data, or a plain data.frame's own columns), returns that
# column's values. Otherwise returns col_or_vec unchanged, on the
# assumption it's already a plain vector.

.resolveMetadataColumn <- function(object, col_or_vec) {
  if (is.character(col_or_vec) && length(col_or_vec) == 1 && .hasMetadataColumn(object, col_or_vec)) {
    if (methods::is(object, "Seurat")) {
      object[[]][[col_or_vec]]
    } else if (methods::is(object, "SingleCellExperiment")) {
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
# Used by extractATAC()'s cell_metadata path for barcode_labels/
# replicate_labels/reported_sex, each of which can be given as:
#   - NULL: falls back to a column named default_col, if cell_metadata has
#     one (erroring if required and it doesn't).
#   - a single string: treated as a column name in cell_metadata.
#   - a vector: used directly, but must be exactly nrow(cell_metadata)
#     long (one value per row/cell)

.resolveCellMetadataColumn <- function(cell_metadata, labels, default_col, param_name, required) {
  n <- nrow(cell_metadata)

  if (is.null(labels)) {
    if (default_col %in% names(cell_metadata)) {
      return(cell_metadata[[default_col]])
    }
    if (required) {
      stop("cell_metadata has no '", default_col, "' column, and no explicit ",
           param_name, " was supplied -- provide one or the other.", call. = FALSE)
    }
    return(NULL)
  }

  if (is.character(labels) && length(labels) == 1 && labels %in% names(cell_metadata)) {
    return(cell_metadata[[labels]])
  }

  if (length(labels) != n) {
    stop(param_name, " must be either a column name in cell_metadata, or a vector the ",
         "same length as cell_metadata (", n, " row(s)) -- got length ", length(labels),
         ". If you meant a column name, check it's actually present: ",
         paste(names(cell_metadata), collapse = ", "), call. = FALSE)
  }
  labels
}

# Collapse a per-cell vector to one value per replicate ---------------------------
#
# First value seen within each replicate, explicitly re-ordered to match
# replicate_order by name.

.collapsePerCellToReplicate <- function(per_cell_values, per_cell_reps, replicate_order) {
  per_replicate <- tapply(per_cell_values, factor(per_cell_reps), function(x) x[1])
  per_replicate <- stats::setNames(as.character(per_replicate), names(per_replicate))
  unname(per_replicate[replicate_order])
}

# Standardize a reported_sex vector to "M"/"F"/NA ---------------------------
#
# Matched loosely (first letter, case-insensitive) -- but critically,
# anything that ISN'T recognizably "M" or "F" after that (an explicit
# "unknown"/"not reported" category, a blank string, or a genuine NA)
# becomes NA here, not left as some other letter. Every place that
# compares a predicted sex against a reported one uses this, so an
# unrecognized reported_sex value is consistently treated as missing --
# never as a known-but-different sex, which would otherwise show up as a
# spurious mismatch.

.standardizeReportedSex <- function(reported_sex) {
  std <- toupper(substr(as.character(reported_sex), 1, 1))
  std[!std %in% c("M", "F")] <- NA_character_
  std
}

# Warn when a supplied parameter won't actually be used ---------------------------
#
# Called at the point where a parameter's provided value is known to be
# ignored, passing the value itself so the warning only fires when the
# caller actually supplied something (not on an already-NULL default).

.warnIfUnused <- function(value, param_name, reason) {
  if (!is.null(value)) {
    warning("Input provided to parameter '", param_name, "' is not used ", reason, ".", call. = FALSE)
  }
  invisible(NULL)
}

# Species seq2sex knowingly does not support, with the reason ---------------------------
.UNSUPPORTED_SPECIES <- c(
  mouse_lemur = paste0("Mouse lemur is not supported: no mouse lemur reference assembly has a Y chromosome ",
                       "(Mmur_3.0, M.murinus_Inina_mat1.0/pat1.0) and none has an XIST gene model, so data ",
                       "mapped to them has no sex marker genes."),
  pig    = paste0("Pig is not supported: no public single-cell data with donors of both sexes was found to check ",
                  "sex markers on (seq2sex 0.2.1). Give your own female_markers/male_markers with another species."),
  cattle = paste0("Cattle is not supported: no public single-cell data with donors of both sexes was found to check ",
                  "sex markers on (seq2sex 0.2.1). Give your own female_markers/male_markers with another species."),
  bonobo = paste0("Bonobo is not supported: no public single-cell data with donors of both sexes was found to check ",
                  "sex markers on (seq2sex 0.2.2). Give your own female_markers/male_markers with another species, ",
                  "e.g. species = \"chimp\" (same Pan gene symbols)."),
  orangutan = paste0("Orangutan is not supported: no public single-cell data with donors of both sexes was found to ",
                     "check sex markers on (seq2sex 0.2.2). Give your own female_markers/male_markers with another ",
                     "species.")
)
.stopUnsupportedSpecies <- function(species) {
  if (is.character(species) && length(species) == 1 && species %in% names(.UNSUPPORTED_SPECIES)) {
    stop(.UNSUPPORTED_SPECIES[[species]], call. = FALSE)
  }
  invisible(NULL)
}
