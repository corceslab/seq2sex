# ---------------------------------------------------------------------------
# donor_labels: which donor each replicate comes from, and whether the calls
# of a donor's replicates agree
# ---------------------------------------------------------------------------

# Resolves donor_labels to a named vector, replicate -> donor.
#   - named vector: used as is (names are replicates).
#   - unnamed vector with one value per input file (batch mode) or per row of
#     the results: matched by position.
#   - a column name of a signal-table input, of cell_metadata, or of the
#     cell metadata of a Seurat or SingleCellExperiment input; or a vector
#     with one value per cell. The replicate of each cell comes from
#     replicate_labels, so the two are read side by side.
.resolveDonorLabels <- function(donor_labels, results, input, replicate_labels, cell_metadata,
                                n_files = NULL) {
  if (is.null(donor_labels)) return(NULL)
  if (!is.null(names(donor_labels))) {
    return(stats::setNames(as.character(donor_labels), names(donor_labels)))
  }
  by_position <- function() {
    if (anyDuplicated(results$replicate)) {
      stop("donor_labels was matched to the results by position, but the replicate names are not unique. ",
           "Give donor_labels as a named vector (names = replicate names).", call. = FALSE)
    }
    stats::setNames(as.character(donor_labels), results$replicate)
  }
  column <- is.character(donor_labels) && length(donor_labels) == 1
  # A table with one row per replicate
  if (.isSignalTable(input)) {
    if (column && donor_labels %in% names(input)) {
      return(stats::setNames(as.character(input[[donor_labels]]), as.character(input$replicate)))
    }
    if (length(donor_labels) == nrow(input)) {
      return(stats::setNames(as.character(donor_labels), as.character(input$replicate)))
    }
    stop("donor_labels must be a column of the signal table, a named vector, or one value per row (",
         nrow(input), " rows); got length ", length(donor_labels), ".", call. = FALSE)
  }
  # Several files, one replicate each
  if (!is.null(n_files) && is.null(cell_metadata) && length(donor_labels) == n_files &&
      nrow(results) == n_files) {
    return(by_position())
  }
  # Per-cell values, read next to the per-cell replicate labels
  per_cell <- NULL
  if (!is.null(cell_metadata)) {
    cell_metadata <- as.data.frame(cell_metadata)
    donors <- .resolveCellMetadataColumn(cell_metadata, donor_labels, "donor", "donor_labels", TRUE)
    reps <- .resolveCellMetadataColumn(cell_metadata, replicate_labels, "replicate", "replicate_labels", TRUE)
    per_cell <- data.frame(replicate = as.character(reps), donor = as.character(donors))
  } else if (methods::is(input, "Seurat") || methods::is(input, "SummarizedExperiment")) {
    n_cells <- ncol(input)
    donors <- .resolveMetadataColumn(input, donor_labels)
    reps <- if (is.null(replicate_labels)) NULL else .resolveMetadataColumn(input, replicate_labels)
    if (length(donors) == n_cells) {
      if (length(reps) != n_cells) {
        stop("donor_labels was given per cell, so replicate_labels must also be a cell metadata column or ",
             "one value per cell. Or give donor_labels as a named vector (names = replicate names).",
             call. = FALSE)
      }
      per_cell <- data.frame(replicate = as.character(reps), donor = as.character(donors))
    }
  }
  if (!is.null(per_cell)) {
    per_cell <- unique(per_cell[!is.na(per_cell$replicate) & !is.na(per_cell$donor), , drop = FALSE])
    return(stats::setNames(per_cell$donor, per_cell$replicate))
  }
  if (length(donor_labels) == nrow(results)) return(by_position())
  stop("donor_labels must be a named vector (names = replicate names, values = donors)",
       if (column) paste0(", or a cell metadata column name; no column '", donor_labels, "' was found") else
         paste0(", or have one value per ", if (!is.null(n_files)) "file" else "replicate", "; got length ",
                length(donor_labels)),
       ".", call. = FALSE)
}

# Adds the donor column to the results and returns the per-donor table
.addDonors <- function(results, donor_map, verbose) {
  donor_map <- donor_map[!is.na(names(donor_map)) & !is.na(donor_map) & nzchar(donor_map)]
  split_reps <- tapply(donor_map, names(donor_map), function(x) length(unique(x)))
  if (any(split_reps > 1)) {
    bad <- names(split_reps)[split_reps > 1]
    stop("Each replicate must come from one donor, but ", length(bad), " replicate(s) have more than one in ",
         "donor_labels (e.g. '", bad[1], "'). Replicates that pool several donors cannot be checked by donor.",
         call. = FALSE)
  }
  donor_map <- donor_map[!duplicated(names(donor_map))]
  results$donor <- unname(donor_map[as.character(results$replicate)])
  if (all(is.na(results$donor))) {
    stop("None of the replicate names (e.g. '", results$replicate[1], "') are in donor_labels (e.g. '",
         names(donor_map)[1], "').", call. = FALSE)
  }

  calls <- results$predicted_sex
  has <- !is.na(results$donor)
  by <- unname(split(calls[has], results$donor[has]))
  donor_names <- sort(unique(results$donor[has]))
  n_of <- function(x, v) sum(!is.na(x) & x == v)
  donors <- tibble::tibble(
    donor = donor_names,
    n_replicates = vapply(by, length, integer(1)),
    n_M = vapply(by, n_of, integer(1), v = "M"),
    n_F = vapply(by, n_of, integer(1), v = "F"),
    n_ambiguous = vapply(by, n_of, integer(1), v = "ambiguous"),
    n_not_called = vapply(by, function(x) sum(is.na(x) | !x %in% c("M", "F", "ambiguous")), integer(1))
  )
  donors$donor_sex <- ifelse(donors$n_M > 0 & donors$n_F > 0, "conflicting",
                             ifelse(donors$n_M > 0, "M", ifelse(donors$n_F > 0, "F", NA_character_)))
  # Agreement can only be judged with two or more M/F calls
  donors$calls_agree <- ifelse(donors$n_M + donors$n_F < 2, NA, !(donors$n_M > 0 & donors$n_F > 0))

  n_missing <- sum(!has)
  if (n_missing > 0) {
    warning(n_missing, " replicate(s) are not in donor_labels (e.g. '", results$replicate[!has][1],
            "'); their donor is NA.", call. = FALSE)
  }
  multi <- donors$n_replicates > 1
  if (!any(multi)) {
    if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Each donor has one replicate, so the calls ",
                         "cannot be compared within donors.")
  } else {
    conflict <- donors$donor[!is.na(donors$calls_agree) & !donors$calls_agree]
    if (length(conflict)) {
      warning(length(conflict), " donor(s) have replicates called both M and F: ",
              paste(utils::head(conflict, 10), collapse = ", "), if (length(conflict) > 10) ", ...",
              ". This can mean mislabeled replicates, or replicates that mix cells of several donors. See the donors ",
              "table and the donor column of the results.", call. = FALSE)
    } else if (verbose) {
      message(format(Sys.time(), "%Y-%m-%d %X"), " : ", sum(multi), " donor(s) with more than one replicate; ",
              "no donor has replicates called both M and F.")
    }
  }
  list(results = results, donors = donors)
}
