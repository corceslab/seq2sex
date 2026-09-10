#' Extract Y/X signal from an ATAC fragment file
#'
#' Direct port of the logic in `SGE-SLURM_ATAC_determineSexFromFrag.sh` /
#' `ATAC_determineSex_output.sh`, wrapped as a function that returns a
#' tibble instead of writing intermediate files. Uses `tabix` to subset to
#' the marker regions first if the fragment file has a `.tbi` index
#' (much faster, lower memory), otherwise falls back to streaming the
#' whole file through `cat`.
#'
#' The original script also summed fragments in a single MALAT1 (chr11)
#' locus as a QC column, but that column never fed the actual sex call
#' (see package README) and a single-locus count is noisy on its own, so
#' it's dropped here. In its place, two sturdier evidence gates -- built
#' from the same X/Y regions already being counted, no extra locus needed:
#' total signal (a depth check) and regions-detected (protects against one
#' noisy region swinging the ratio, the ATAC analogue of the RNA-seq
#' extractor's `min_y_genes`/`min_x_genes`).
#'
#' @param frag_file path to a bgzipped ATAC fragment file (`*.tsv.gz`).
#' @param markers a markers tibble from
#'   `getSexMarkers(assay = "atac", ...)`, with columns `chrom`, `start`,
#'   `end`, `class` (`"x"`/`"y"` only -- no control region, see Details).
#' @param sample_name sample identifier for the output; defaults to
#'   `frag_file`'s basename with `.tsv.gz` stripped (matches the original
#'   script's prefix convention).
#' @param min_total_signal minimum total fragments across all X+Y regions
#'   combined to trust a score (depth gate). Default 0 (off) -- the right
#'   value depends on your typical per-sample depth and region sizes, so
#'   it's left unset rather than guessed; set it once you've looked at the
#'   distribution of `total_signal` across a batch of real samples.
#' @param min_x_regions_detected,min_y_regions_detected minimum number of
#'   individual X/Y regions (out of however many are in `markers`) with
#'   nonzero coverage to trust a score. Defaults: 1 and 1 (looser than the
#'   RNA-seq extractor's `min_x_genes = 1`/`min_y_genes = 2` -- ATAC has
#'   far more X regions than genes typically available in RNA-seq, so
#'   tighten these once you know your bed file's region count and typical
#'   depth).
#'
#' @return a one-row tibble: `sample`, `y_signal`, `x_signal` (summed
#'   fragment counts), `total_signal`, `n_x_regions_detected`,
#'   `n_y_regions_detected`, `evidence_ok`.
#'
#' @export
extractATAC <- function(frag_file, markers, sample_name = NULL,
                                 min_total_signal = 0,
                                 min_x_regions_detected = 1,
                                 min_y_regions_detected = 1) {
  checkDependencies("atac")

  if (is.null(sample_name)) {
    sample_name <- sub("\\.tsv\\.gz$", "", basename(frag_file))
  }

  bed_file <- tempfile(fileext = ".bed")
  on.exit(unlink(bed_file), add = TRUE)
  utils::write.table(markers[, c("chrom", "start", "end")], bed_file,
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

  counts <- utils::read.delim(counts_file, header = FALSE,
                               col.names = c("chrom", "start", "end", "n_frags"))
  counts$class <- dplyr::case_when(
    counts$chrom == "chrX" ~ "x",
    counts$chrom == "chrY" ~ "y",
    TRUE ~ NA_character_
  )

  .summariseATAC(counts, sample_name, min_total_signal,
                 min_x_regions_detected, min_y_regions_detected)
}

#' Run extractATAC() over a manifest of fragment files
#'
#' One row per file. Each file is independent, so swap `apply_fun` for
#' `parallel::mclapply` (with `mc.cores`) or `furrr::future_map` to
#' parallelize -- this function intentionally does not know about SGE,
#' SLURM, or any scheduler. If you want cluster-level parallelism instead
#' of local, submit one job per file/chunk yourself and call
#' `extractATAC()` (or `predictSex()`) inside each job -- see
#' `inst/scripts/` for the original qsub/sbatch-based approach, kept
#' outside the package on purpose.
#'
#' @param frag_files character vector of fragment file paths.
#' @param markers as in `extractATAC()`.
#' @param apply_fun mapping function, default `lapply`.
#'
#' @return a tibble, one row per file, with an `error` column (NA on
#'   success) so one bad file doesn't halt the whole batch.
#' @export
extractATACBatch <- function(frag_files, markers, apply_fun = lapply) {
  results <- apply_fun(frag_files, function(f) {
    tryCatch(
      dplyr::mutate(extractATAC(f, markers), error = NA_character_),
      error = function(e) tibble::tibble(
        sample = sub("\\.tsv\\.gz$", "", basename(f)),
        y_signal = NA_real_, x_signal = NA_real_, total_signal = NA_real_,
        n_x_regions_detected = NA_integer_, n_y_regions_detected = NA_integer_,
        evidence_ok = NA,
        error = conditionMessage(e)
      )
    )
  })
  dplyr::bind_rows(results)
}
