#' Predict sex from sequencing data, any supported modality
#'
#' Single entry point: looks up the right marker reference, runs the
#' matching extractor, and classifies the result with `classifySex()`.
#'
#' @param input for `modality = "ATAC"`: path to a fragment file. For
#'   `"WGS"`: path to an indexed BAM/CRAM. For `"RNA"`: a Seurat,
#'   SingleCellExperiment, or plain matrix object (see `extractRNA()`).
#'   Note `extractRNA()` itself calls this parameter `object`, matching
#'   the convention used for the same flexible-input concept in CHOIR and
#'   permuteDE; it's called `input` here because this function's first
#'   argument is sometimes a file path instead (ATAC/WGS), which isn't
#'   what `object` means in those sibling packages.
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
#'   other class. For WGS, the shipped `autosome_control` chroms are
#'   always kept regardless of these arguments, since they're a
#'   normalization reference, not a classification marker set. If you
#'   want full control over the combined tibble instead,
#'   `extractATAC()`/`extractRNA()`/`extractWGS()` still accept a
#'   `markers` tibble directly, bypassing this override mechanism and
#'   `getSexMarkers()` entirely.
#' @param male_threshold,female_threshold,pseudocount passed to
#'   `classifySex()`. If left `NULL`, modality-specific defaults are used
#'   (see Details) -- pass explicit values to override.
#' @param ... passed through to the modality-specific extractor (e.g.
#'   `replicate_col`/`use_assay`/`min_cells` for RNA).
#'
#' @return a tibble combining the extractor's columns with `ratio` and
#'   `sex` from `classifySex()`.
#'
#' @details
#' Default thresholds (override via `male_threshold`/`female_threshold` if
#' your own validation data suggests otherwise):
#' - `RNA`:  male > 1, female <= 0.1
#' - `ATAC`: male > 0.5, female <= 0.1
#' - `WGS`:  male > 0.5, female <= 0.1
#'
#' `modality` is passed straight through to `getSexMarkers()`'s `assay`
#' argument with no translation -- both use the same `"ATAC"`/`"WGS"`/`"RNA"`
#' vocabulary.
#'
#' **Why `female_markers`/`male_markers` instead of one `markers`
#' argument.** Thinking in terms of "here are my female markers, here are
#' my male markers" is the more natural way to reach for a custom marker
#' set than building a tibble with a `class` column by hand. It also
#' avoids treating `"female"`/`"male"` as if they were fixed,
#' chromosome-parallel categories -- a marker only has to indicate one sex
#' or the other, it doesn't have to be X- or Y-linked, or even chromosomal
#' at all (see `?getSexMarkers` and `?classifySex` Details).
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

  dplyr::bind_cols(signal, cls[, c("ratio", "sex")])
}

# Splices user-supplied female_markers/male_markers into a getSexMarkers()
# reference tibble, replacing only the "female"/"male" classification rows
# -- any other rows (e.g. WGS's autosome_control chroms) pass through
# untouched, since these arguments are for overriding classification
# markers specifically, not the whole reference. If only one of
# female_markers/male_markers is supplied, the other class's shipped rows
# are kept rather than dropped.
.overrideMarkers <- function(markers, modality, female_markers, male_markers) {
  other_rows <- markers[!(markers$class %in% c("female", "male")), , drop = FALSE]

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

  tibble::as_tibble(dplyr::bind_rows(other_rows, female_rows, male_rows))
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
        ratio = NA_real_, sex = NA_character_, error = conditionMessage(e)
      )
    )
  })
  dplyr::bind_rows(results)
}
