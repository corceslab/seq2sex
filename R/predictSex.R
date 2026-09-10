#' Predict sex from sequencing data, any supported modality
#'
#' Single entry point: looks up the right marker reference, runs the
#' matching extractor, and classifies the result with `classifySex()`.
#'
#' @param input for `modality = "atac"`: path to a fragment file. For
#'   `"wgs"`: path to an indexed BAM/CRAM. For `"rnaseq"`: a Seurat,
#'   SingleCellExperiment, or plain matrix object (see `extractRNA()`).
#'   Note `extractRNA()` itself calls this parameter `object`, matching
#'   the convention used for the same flexible-input concept in CHOIR and
#'   permuteDE; it's called `input` here because this function's first
#'   argument is sometimes a file path instead (atac/wgs), which isn't
#'   what `object` means in those sibling packages.
#' @param modality one of `"atac"`, `"wgs"`, `"rnaseq"`.
#' @param species one of `"human"`, `"mouse"`.
#' @param genome_build required for `"atac"`/`"wgs"` (e.g. `"hg38"`).
#' @param male_threshold,female_threshold,pseudocount passed to
#'   `classifySex()`. If left `NULL`, modality-specific defaults are used
#'   (see Details) -- pass explicit values to override.
#' @param ... passed through to the modality-specific extractor (e.g.
#'   `replicate_col`/`use_assay`/`min_nuclei` for rnaseq).
#'
#' @return a tibble combining the extractor's columns with `ratio` and
#'   `sex` from `classifySex()`.
#'
#' @details
#' Default thresholds (override via `male_threshold`/`female_threshold` if
#' your own validation data suggests otherwise):
#' - `rnaseq`: male > 1, female <= 0.1
#' - `atac`:   male > 0.5, female <= 0.1
#' - `wgs`:    male > 0.5, female <= 0.1
#'
#' @export
predictSex <- function(input,
                         modality = c("atac", "wgs", "rnaseq"),
                         species = c("human", "mouse"),
                         genome_build = NULL,
                         male_threshold = NULL,
                         female_threshold = NULL,
                         pseudocount = 1,
                         ...) {
  modality <- match.arg(modality)
  species <- match.arg(species)

  defaults <- list(
    rnaseq = list(male = 1,   female = 0.1),
    atac   = list(male = 0.5, female = 0.1),
    wgs    = list(male = 0.5, female = 0.1)
  )
  if (is.null(male_threshold))   male_threshold   <- defaults[[modality]]$male
  if (is.null(female_threshold)) female_threshold <- defaults[[modality]]$female

  markers <- getSexMarkers(species = species, assay = modality, genome_build = genome_build)

  signal <- switch(modality,
    atac   = extractATAC(input, markers, ...),
    wgs    = extractWGS(input, markers, ...),
    rnaseq = extractRNA(object = input, markers = markers, ...)
  )

  evidence_ok <- if (!is.null(signal[["evidence_ok"]])) signal[["evidence_ok"]] else TRUE

  cls <- classifySex(
    y_signal = signal$y_signal,
    x_signal = signal$x_signal,
    pseudocount = pseudocount,
    male_threshold = male_threshold,
    female_threshold = female_threshold,
    evidence_ok = evidence_ok
  )

  dplyr::bind_cols(signal, cls[, c("ratio", "sex")])
}

#' Run predictSex() over a manifest of files (atac/wgs)
#'
#' Convenience wrapper for the two file-based modalities. Each file is
#' independent, so swap `apply_fun` for `parallel::mclapply()` (with
#' `mc.cores`) or `furrr::future_map()` for local parallelism. This
#' function has no knowledge of SGE/SLURM/any scheduler by design -- if you
#' want cluster-level parallelism, submit one job per file/chunk yourself
#' (each job just calls `predictSex()`); see `inst/scripts/` for the
#' original qsub/sbatch-based approach, kept outside the package.
#'
#' @inheritParams predictSex
#' @param files character vector of file paths.
#' @param apply_fun mapping function, default `lapply`.
#'
#' @export
predictSexBatch <- function(files, modality, species, genome_build = NULL,
                               apply_fun = lapply, ...) {
  modality <- match.arg(modality, c("atac", "wgs"))
  results <- apply_fun(files, function(f) {
    tryCatch(
      predictSex(f, modality = modality, species = species,
                  genome_build = genome_build, ...),
      error = function(e) tibble::tibble(
        sample = basename(f), y_signal = NA_real_, x_signal = NA_real_,
        ratio = NA_real_, sex = NA_character_, error = conditionMessage(e)
      )
    )
  })
  dplyr::bind_rows(results)
}
