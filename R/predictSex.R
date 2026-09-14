#' Predict sex from sequencing data, any supported modality
#'
#' Single entry point: looks up the right marker reference, runs the
#' matching extractor, and classifies the result with `classifySex()`.
#'
#' @param input for `modality = "ATAC"`: path to a fragment file. For
#'   `"WGS"`: path to an indexed BAM/CRAM. For `"RNA"`: a Seurat,
#'   SingleCellExperiment, or plain matrix object (see `extractRNA()`).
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
#' @param reported_sex optional -- a known/reported sex to check the call
#'   against, adding `reported_sex` and `sex_mismatch` columns to the
#'   output. Values are matched loosely (first letter, case-insensitive), so 
#'   `"M"`/`"F"` and `"male"`/`"female"` both work. Default `NULL` skips the 
#'   check entirely.
#' @param ... passed through to the modality-specific extractor (e.g.
#'   `replicate_labels`/`use_assay`/`min_cells` for RNA).
#'
#' @return a tibble combining the extractor's columns with `ratio` and
#'   `predicted_sex` from `classifySex()`. If `reported_sex` is supplied,
#'   also `reported_sex` (the resolved, matched value) and `sex_mismatch`
#'   (logical -- `NA` rather than `TRUE`/`FALSE` when `predicted_sex`
#'   itself is `"ambiguous"`/`"insufficient_evidence"`, since comparing a
#'   non-confident call against a reported sex isn't a meaningful "mismatch").
#'
#' @details
#' Default thresholds (override via `male_threshold`/`female_threshold` if
#' your own validation data suggests otherwise):
#' - `RNA`:  male > 1, female <= 0.1
#' - `ATAC`: male > 0.5, female <= 0.1
#' - `WGS`:  male > 0.5, female <= 0.1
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
                         ...) {
  modality <- match.arg(modality)
  species <- match.arg(species)

  defaults <- list(
    RNA  = list(male = 1,   female = 0.1),
    ATAC = list(male = 0.5, female = 0.1),
    WGS  = list(male = 0.5, female = 0.1)
  )
  if (is.null(male_threshold))   male_threshold   <- defaults[[modality]]$male
  if (is.null(female_threshold)) female_threshold <- defaults[[modality]]$female

  markers <- getSexMarkers(species = species, assay = modality, genome_build = genome_build)

  if (!is.null(female_markers) || !is.null(male_markers)) {
    markers <- .overrideMarkers(markers, modality, female_markers, male_markers)
  }

  signal <- switch(modality,
    ATAC = extractATAC(input, markers, ...),
    WGS  = extractWGS(input, markers, ...),
    RNA  = extractRNA(object = input, markers = markers, ...)
  )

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
    output <- .addSexMismatch(output, input, modality, reported_sex, ...)
  }

  output
}

# Resolves user-supplied reported_sex and adds reported_sex/sex_mismatch
# columns. Mirrors permuteDE's runDE() convention: labels can be given as
# either a metadata column name (resolved from the object) or a plain
# vector, not just one or the other -- see .resolveMetadataColumn() below.
.addSexMismatch <- function(output, input, modality, reported_sex, ...) {
  dots <- list(...)

  resolved <- if (is.character(reported_sex) && length(reported_sex) == 1 &&
                  modality == "RNA" && .hasMetadataColumn(input, reported_sex)) {
    replicate_labels <- dots[["replicate_labels"]]
    if (is.null(replicate_labels)) {
      stop("reported_sex was given as a metadata column name, but replicate_labels ",
           "wasn't supplied -- reported_sex needs it to know how to collapse ",
           "per-cell values down to one value per replicate.", call. = FALSE)
    }
    per_cell_reps <- .resolveMetadataColumn(input, replicate_labels)
    per_cell_reported_sex <- .resolveMetadataColumn(input, reported_sex)
    as.character(tapply(per_cell_reported_sex, factor(per_cell_reps), function(x) x[1]))
  } else if (!is.null(names(reported_sex))) {
    unname(reported_sex[output$sample])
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

# Small, self-contained metadata resolution helpers -- deliberately not
# refactored to share code with .getMatrix.Seurat()/
# .getMatrix.SingleCellExperiment() in HelperUtils.R (same tradeoff as
# getMarkerCPM() in PlottingUtils.R: a few duplicated lines here is lower
# risk than touching already-tested internals for a feature that's
# optional and orthogonal to the main extraction path).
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

#' Run predictSex() over a manifest of files (ATAC/WGS)
#'
#' Convenience wrapper for the two file-based modalities. Each file is
#' independent, so swap `apply_fun` for `parallel::mclapply()` (with
#' `mc.cores`) or `furrr::future_map()` for local parallelism. This
#' function has no knowledge of SGE/SLURM/any scheduler by design -- if you
#' want cluster-level parallelism instead, submit one job per file/chunk
#' yourself, with each job calling `predictSex()`.
#'
#' @inheritParams predictSex
#' @param files character vector of file paths.
#' @param apply_fun mapping function, default `lapply`.
#'
#' @export
predictSexBatch <- function(files, modality, species, genome_build = NULL,
                               apply_fun = lapply, ...) {
  modality <- match.arg(modality, c("ATAC", "WGS"))
  results <- apply_fun(files, function(f) {
    tryCatch(
      predictSex(f, modality = modality, species = species,
                  genome_build = genome_build, ...),
      error = function(e) tibble::tibble(
        sample = basename(f), male_signal = NA_real_, female_signal = NA_real_,
        ratio = NA_real_, predicted_sex = NA_character_, error = conditionMessage(e)
      )
    )
  })
  dplyr::bind_rows(results)
}
