#' Predict sex from sequencing data, any supported modality
#'
#' Single entry point: looks up the right marker reference, runs the
#' matching extractor, and classifies the result with `classifySex()`.
#' Accepts either a single input, or -- for `"ATAC"`/`"WGS"` only -- a
#' vector of file paths to process as a batch, optionally in parallel.
#'
#' @param input for `modality = "ATAC"`: path to a fragment file, or a
#'   character vector of paths to process as a batch. For `"WGS"`: path
#'   to an indexed BAM/CRAM, or a vector of paths. For `"RNA"`: a single
#'   Seurat, SingleCellExperiment, or plain matrix object (see
#'   `extractRNA()`) -- RNA doesn't support a vector `input`, since one
#'   call already handles many samples via `replicate_labels`.
#' @param modality one of `"ATAC"`, `"WGS"`, `"RNA"`.
#' @param species one of `"human"`, `"mouse"`.
#' @param genome_build required for `"ATAC"`/`"WGS"` (e.g. `"hg38"`).
#' @param female_markers,male_markers optional overrides for the shipped
#'   marker reference from `getSexMarkers()` -- see Details. Shape depends
#'   on `modality`:
#'   \itemize{
#'     \item `"RNA"`: character vector(s) of gene symbols.
#'     \item `"WGS"`: character vector(s) of chromosome names (e.g. `"chrX"`).
#'     \item `"ATAC"`: data frame(s) with `chrom`/`start`/`end` columns.
#'   }
#'   Supplying only one of the two keeps the shipped default for the
#'   other class. If you want full control over the combined tibble
#'   instead, `extractATAC()`/`extractRNA()`/`extractWGS()` still accept a
#'   `markers` tibble directly, bypassing this override mechanism and
#'   `getSexMarkers()` entirely.
#' @param male_threshold,female_threshold,pseudocount passed to
#'   `classifySex()`. If left `NULL`, modality-specific defaults are used
#'   (see Details) -- pass explicit values to override.
#' @param reported_sex optional -- a reported sex to check the call
#'   against, adding `reported_sex` and `sex_mismatch` columns to the
#'   output. Values are matched loosely (first letter, case-insensitive), so 
#'   `"M"`/`"F"` and `"male"`/`"female"` both work. Default `NULL` skips the 
#'   check entirely. Accepted forms:
#'   \itemize{
#'     \item A **named vector**, matched to the output's `sample` column by
#'     name -- works for any modality.
#'     \item For `"RNA"` only, a **metadata column name** (a single string)
#'     already present on `input` (Seurat/`SingleCellExperiment`) -- resolved
#'     per cell, then collapsed to one value per replicate via
#'     `replicate_labels` (first value seen within each replicate).
#'     \item For `"RNA"` only, an **unnamed vector with one value per cell**
#'     in `input` -- collapsed the same way as the metadata-column-name form
#'     above. Deliberately *not* one value per replicate: trusting the
#'     post-pseudobulk replicate order would risk silently misaligning a
#'     donor with the wrong reported sex if that order isn't obvious, so
#'     RNA's unnamed-vector form is validated against cell count instead.
#'     \item For `"ATAC"`/`"WGS"` only, an **unnamed vector the same length
#'     as `input`** in batch mode (matched positionally, in the same order),
#'     or a single value for a single `input`.
#'   }
#' @param replicate_labels for `"RNA"`, passed straight to `extractRNA()`
#'   as usual (a metadata column name, or a vector of replicate labels).
#'   For `"ATAC"`/`"WGS"`, overrides the sample identifier that would
#'   otherwise be derived from each file's name: a single value for a
#'   single `input`, or a vector the same length as `input` (in the same
#'   order) for batch mode. Leave `NULL` when using ATAC's `cell_metadata`
#'   (passed via `...`) -- that produces multiple output rows from one
#'   file, so there's no single name to assign; see `extractATAC()`.
#' @param n_cores batch mode only (`"ATAC"`/`"WGS"` with a vector
#'   `input`): number of cores to parallelize across via
#'   `pbmcapply::pbmclapply()`. Default `1` (serial). Ignored otherwise.
#' @param ... passed through to the modality-specific extractor -- e.g.
#'   `use_assay`/`min_cells` for RNA, or `cell_metadata` for ATAC (splits
#'   one pooled, multi-donor fragment file into one row per donor; see
#'   `extractATAC()`). If `cell_metadata` has a `reported_sex` column,
#'   `sex_mismatch` is computed from it automatically, the same as passing
#'   `reported_sex` directly.
#'
#' @return a list, mirroring permuteDE's `runDE()`:
#'   \describe{
#'     \item{results}{a tibble combining the extractor's columns with
#'     `ratio` and `predicted_sex` from `classifySex()`. If `reported_sex`
#'     is supplied, also `reported_sex` (the resolved, matched value) and
#'     `sex_mismatch` (logical -- `NA` rather than `TRUE`/`FALSE` when
#'     `predicted_sex` itself is `"ambiguous"`/`"insufficient_evidence"`,
#'     since comparing a non-confident call against a reported sex isn't a
#'     meaningful "mismatch"). In batch mode, one row per input file; a
#'     file that errors gets a row of `NA`s plus an `error` column with
#'     the failure message, rather than stopping the whole batch.}
#'     \item{parameters}{a list recording the values actually used --
#'     `modality`, `species`, `genome_build`, `male_threshold`,
#'     `female_threshold`, `pseudocount` -- with any modality-specific
#'     defaults already resolved (not `NULL`, even if you left them
#'     unset).}
#'   }
#'
#' @details
#' Default thresholds (override via `male_threshold`/`female_threshold` if
#' your own validation data suggests otherwise):
#' - `RNA`:  male > 1, female <= 0.1
#' - `ATAC`: male > 0.5, female <= 0.1
#' - `WGS`:  male > 0.5, female <= 0.2
#'
#' @export
predictSex <- function(input,
                         modality = c("ATAC", "WGS", "RNA"),
                         species = c("human", "mouse"),
                         genome_build = NULL,
                         female_markers = NULL,
                         male_markers = NULL,
                         male_threshold = NULL,
                         female_threshold = NULL,
                         pseudocount = 1,
                         reported_sex = NULL,
                         replicate_labels = NULL,
                         n_cores = 1,
                         ...) {
  modality <- match.arg(modality)
  species <- match.arg(species)

  # Markers
  defaults <- list(
    RNA  = list(male = 1,   female = 0.1),
    ATAC = list(male = 0.5, female = 0.1),
    WGS  = list(male = 0.5, female = 0.2)
  )
  if (is.null(male_threshold))   male_threshold   <- defaults[[modality]]$male
  if (is.null(female_threshold)) female_threshold <- defaults[[modality]]$female

  markers <- getSexMarkers(species = species, assay = modality, genome_build = genome_build)
  if (!is.null(female_markers) || !is.null(male_markers)) {
    markers <- .overrideMarkers(markers, modality, female_markers, male_markers)
  }

  # Record parameters
  parameters <- list(
    modality = modality,
    species = species,
    genome_build = genome_build,
    male_threshold = male_threshold,
    female_threshold = female_threshold,
    pseudocount = pseudocount
  )

  is_batch <- modality %in% c("ATAC", "WGS") && length(input) > 1

  if (!is_batch) {
    if (!is.null(replicate_labels) && length(replicate_labels) > 1 && modality != "RNA") {
      stop("replicate_labels must be a single value for a single input (length ",
           length(replicate_labels), " given) -- did you mean to pass a vector ",
           "of files as input too?", call. = FALSE)
    }
    results <- .predictSexOne(
      input = input, modality = modality, markers = markers,
      male_threshold = male_threshold, female_threshold = female_threshold,
      pseudocount = pseudocount, reported_sex = reported_sex,
      replicate_labels = replicate_labels, ...
    )
    return(list(results = results, parameters = parameters))
  }

  # --- Batch mode: modality is "ATAC" or "WGS", input is a vector of files ---
  n <- length(input)

  if (!is.null(reported_sex) && length(reported_sex) != n) {
    stop("reported_sex must be the same length as input (", n, " files), got ",
         length(reported_sex), ". Batch mode matches reported_sex to input ",
         "positionally, not by name.", call. = FALSE)
  }
  if (!is.null(replicate_labels) && length(replicate_labels) != n) {
    stop("replicate_labels must be the same length as input (", n, " files), got ",
         length(replicate_labels), ".", call. = FALSE)
  }

  run_one <- function(i) {
    this_reported_sex <- if (is.null(reported_sex)) NULL else reported_sex[[i]]
    this_replicate_label <- if (is.null(replicate_labels)) NULL else replicate_labels[[i]]
    tryCatch(
      .predictSexOne(
        input = input[[i]], modality = modality, markers = markers,
        male_threshold = male_threshold, female_threshold = female_threshold,
        pseudocount = pseudocount, reported_sex = this_reported_sex,
        replicate_labels = this_replicate_label, ...
      ),
      error = function(e) tibble::tibble(
        sample = if (!is.null(this_replicate_label)) this_replicate_label
                 else tools::file_path_sans_ext(basename(input[[i]])),
        male_signal = NA_real_, female_signal = NA_real_,
        ratio = NA_real_, predicted_sex = NA_character_,
        error = conditionMessage(e)
      )
    )
  }

  if (n_cores > 1) {
    if (!requireNamespace("pbmcapply", quietly = TRUE)) {
      stop("Package 'pbmcapply' is required for n_cores > 1 (install.packages('pbmcapply'))", call. = FALSE)
    }
    results_list <- pbmcapply::pbmclapply(seq_len(n), run_one, mc.cores = n_cores)
  } else {
    results_list <- lapply(seq_len(n), run_one)
  }

  list(results = dplyr::bind_rows(results_list), parameters = parameters)
}

# Runs predictSex() for a single input (one file, or one RNA object) --
# extraction, classification, and the optional reported_sex mismatch
# check, given already-resolved markers/thresholds.
.predictSexOne <- function(input, modality, markers,
                           male_threshold, female_threshold, pseudocount,
                           reported_sex, replicate_labels, ...) {
  signal <- switch(modality,
    ATAC = extractATAC(input, markers, sample_name = replicate_labels, ...),
    WGS  = extractWGS(input, markers, sample_name = replicate_labels, ...),
    RNA  = extractRNA(object = input, markers = markers, replicate_labels = replicate_labels, ...)
  )

  # ATAC's cell_metadata path (pooled multi-donor fragment files) can bake
  # a reported_sex column directly into the extractor's own output,
  # already collapsed to one value per replicate. If the caller didn't
  # ALSO pass reported_sex explicitly, treat that baked-in column as if
  # they had, so sex_mismatch still gets computed -- an explicit
  # reported_sex argument always wins if both are supplied.
  if (is.null(reported_sex) && "reported_sex" %in% names(signal)) {
    reported_sex <- stats::setNames(signal$reported_sex, signal$sample)
    signal$reported_sex <- NULL
  }

  evidence_ok <- if (!is.null(signal[["evidence_ok"]])) signal[["evidence_ok"]] else TRUE

  cls <- classifySex(
    male_signal = signal$male_signal,
    female_signal = signal$female_signal,
    pseudocount = pseudocount,
    male_threshold = male_threshold,
    female_threshold = female_threshold,
    evidence_ok = evidence_ok
  )

  output <- dplyr::bind_cols(signal, cls[, c("ratio", "predicted_sex")])

  if (!is.null(reported_sex)) {
    output <- .addSexMismatch(output, input, modality, reported_sex, replicate_labels)
  }

  output
}

# Resolves user-supplied reported_sex and adds reported_sex/sex_mismatch
# columns. Mirrors permuteDE's runDE() convention: labels can be given as
# either a metadata column name (resolved from the object) or a plain
# vector, not just one or the other -- see .resolveMetadataColumn() below.
.addSexMismatch <- function(output, input, modality, reported_sex, replicate_labels = NULL) {
  is_metadata_col_name <- is.character(reported_sex) && length(reported_sex) == 1 &&
    modality == "RNA" && .hasMetadataColumn(input, reported_sex)
  is_named <- !is.null(names(reported_sex))

  resolved <- if (is_metadata_col_name) {
    if (is.null(replicate_labels)) {
      stop("reported_sex was given as a metadata column name, but replicate_labels ",
           "wasn't supplied -- reported_sex needs it to know how to collapse ",
           "per-cell values down to one value per replicate.", call. = FALSE)
    }
    .collapsePerCellToReplicate(
      .resolveMetadataColumn(input, reported_sex),
      .resolveMetadataColumn(input, replicate_labels),
      output$sample
    )
  } else if (is_named) {
    unname(reported_sex[output$sample])
  } else if (modality == "RNA") {
    # Unnamed plain vector for RNA: required to be one value per CELL, not
    # one per replicate -- collapsing happens here internally, using the
    # same replicate_labels used for pseudobulking, rather than trusting
    # that the caller already knows (and matched) the post-pseudobulk row
    # order, which isn't guaranteed and would risk silently pairing a
    # donor with the wrong reported sex.
    n_cells <- ncol(input)
    if (length(reported_sex) != n_cells) {
      stop("For RNA, an unnamed reported_sex vector must have one value per ",
           "cell (", n_cells, " cells in `input`), not one per replicate -- ",
           "got length ", length(reported_sex), ". This avoids relying on the ",
           "post-pseudobulk replicate order, which isn't guaranteed to match ",
           "what you'd expect. Use a named vector (matched by sample) or a ",
           "metadata column name instead if you already have one value per ",
           "replicate.", call. = FALSE)
    }
    if (is.null(replicate_labels)) {
      stop("reported_sex was given as a per-cell vector, but replicate_labels ",
           "wasn't supplied -- reported_sex needs it to know how to collapse ",
           "per-cell values down to one value per replicate.", call. = FALSE)
    }
    .collapsePerCellToReplicate(
      reported_sex,
      .resolveMetadataColumn(input, replicate_labels),
      output$sample
    )
  } else {
    if (length(reported_sex) != nrow(output)) {
      stop("reported_sex must be a metadata column name, a named vector matched ",
           "by sample, or an unnamed vector the same length as the output (",
           nrow(output), " row(s)).", call. = FALSE)
    }
    as.character(reported_sex)
  }

  output$reported_sex <- resolved
  reported_std <- toupper(substr(resolved, 1, 1))
  output$sex_mismatch <- dplyr::case_when(
    output$predicted_sex %in% c("ambiguous", "insufficient_evidence") ~ NA,
    is.na(reported_std) ~ NA,
    TRUE ~ output$predicted_sex != reported_std
  )
  output
}

# Collapse a per-cell vector to one value per replicate ---------------------------
#
# First value seen within each replicate, explicitly re-ordered to match
# sample_order by name. Never relies on tapply()'s own (alphabetical)
# ordering happening to line up with the caller's actual row order, which
# isn't guaranteed -- this is the fix for exactly the kind of
# donor-ordering mismatch that motivated this function existing at all.

.collapsePerCellToReplicate <- function(per_cell_values, per_cell_reps, sample_order) {
  per_replicate <- tapply(per_cell_values, factor(per_cell_reps), function(x) x[1])
  per_replicate <- stats::setNames(as.character(per_replicate), names(per_replicate))
  unname(per_replicate[sample_order])
}

# Small, self-contained metadata resolution helpers
.hasMetadataColumn <- function(object, col) {
  if (methods::is(object, "Seurat")) {
    col %in% colnames(object[[]])
  } else if (methods::is(object, "SingleCellExperiment")) {
    col %in% colnames(SummarizedExperiment::colData(object))
  } else {
    FALSE
  }
}

.resolveMetadataColumn <- function(object, col_or_vec) {
  if (is.character(col_or_vec) && length(col_or_vec) == 1 && .hasMetadataColumn(object, col_or_vec)) {
    if (methods::is(object, "Seurat")) {
      object[[]][[col_or_vec]]
    } else {
      SummarizedExperiment::colData(object)[[col_or_vec]]
    }
  } else {
    col_or_vec
  }
}

# Splices user-supplied female_markers/male_markers into a getSexMarkers()
# reference tibble, replacing the "female"/"male" classification rows.
# If only one of female_markers/male_markers is supplied, the other
# class's shipped rows are kept rather than dropped.
.overrideMarkers <- function(markers, modality, female_markers, male_markers) {
  build_rows <- function(x, cls) {
    if (is.null(x)) return(NULL)
    if (modality == "ATAC") {
      if (!is.data.frame(x) || !all(c("chrom", "start", "end") %in% names(x))) {
        stop("For modality = 'ATAC', female_markers/male_markers must be data ",
             "frames with chrom/start/end columns.", call. = FALSE)
      }
      x <- x[, c("chrom", "start", "end")]
      x$class <- cls
      x
    } else if (modality == "WGS") {
      tibble::tibble(chrom = as.character(x), class = cls)
    } else {
      tibble::tibble(gene = as.character(x), class = cls)
    }
  }

  female_rows <- build_rows(female_markers, "female")
  male_rows   <- build_rows(male_markers, "male")

  if (is.null(female_rows)) female_rows <- markers[markers$class == "female", , drop = FALSE]
  if (is.null(male_rows))   male_rows   <- markers[markers$class == "male", , drop = FALSE]

  id_col <- if (modality == "RNA") "gene" else "chrom"
  overlap <- intersect(female_rows[[id_col]], male_rows[[id_col]])
  if (length(overlap) > 0) {
    stop("The following marker(s) appear in both female_markers and ",
         "male_markers, which isn't a sensible marker set: ",
         paste(overlap, collapse = ", "), call. = FALSE)
  }

  tibble::as_tibble(dplyr::bind_rows(female_rows, male_rows))
}
