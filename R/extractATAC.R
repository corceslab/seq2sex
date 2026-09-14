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
