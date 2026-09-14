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
#'   script's prefix convention).
#' @param min_total_signal minimum total fragments across all female+male
#'   regions combined to trust a score (depth gate). Default 0 (off) -- the
#'   right value depends on your typical per-sample depth and region sizes.
#' @param min_female_regions_detected,min_male_regions_detected minimum number
#'   of individual female/male regions (out of however many are in `markers`)
#'   with nonzero coverage to trust a score. Defaults: 1 and 1.
#'
#' @return a one-row tibble: `sample`, `male_signal`, `female_signal` (summed
#'   fragment counts), `total_signal`, `n_female_regions_detected`,
#'   `n_male_regions_detected`, `evidence_ok`.
#'
#' @export
extractATAC <- function(frag_file, 
                        markers, 
                        sample_name = NULL,
                        min_total_signal = 0,
                        min_female_regions_detected = 1,
                        min_male_regions_detected = 1) {
  checkDependencies("ATAC")
  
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
    counts$chrom == "chrX" ~ "female",
    counts$chrom == "chrY" ~ "male",
    TRUE ~ NA_character_
  )
  
  .summariseATAC(counts, sample_name, min_total_signal,
                 min_female_regions_detected, min_male_regions_detected)
}

#' Run extractATAC() over a manifest of fragment files
#'
#' One row per file. Each file is independent, so this parallelizes via
#' `pbmcapply::pbmclapply()`.
#'
#' @param frag_files character vector of fragment file paths.
#' @param markers as in `extractATAC()`.
#' @param n_cores number of cores to use. Default `NULL` resolves to
#'   `max(1, parallel::detectCores() - 2)`.
#'
#' @return a tibble, one row per file, with an `error` column (NA on
#'   success) so one bad file doesn't halt the whole batch.
#' @export
extractATACBatch <- function(frag_files, 
                             markers, 
                             n_cores = NULL) {
  if (!requireNamespace("pbmcapply", quietly = TRUE)) {
    stop("Package 'pbmcapply' is required for extractATACBatch() (install.packages('pbmcapply'))", call. = FALSE)
  }
  if (is.null(n_cores)) {
    n_cores <- max(1, parallel::detectCores() - 2)
  }
  
  results <- pbmcapply::pbmclapply(frag_files, FUN = function(f) {
    tryCatch(
      dplyr::mutate(extractATAC(f, markers), error = NA_character_),
      error = function(e) tibble::tibble(
        sample = sub("\\.tsv\\.gz$", "", basename(f)),
        male_signal = NA_real_, female_signal = NA_real_, total_signal = NA_real_,
        n_female_regions_detected = NA_integer_, n_male_regions_detected = NA_integer_,
        evidence_ok = NA,
        error = conditionMessage(e)
      )
    )
  }, mc.cores = n_cores)
  
  dplyr::bind_rows(results)
}
