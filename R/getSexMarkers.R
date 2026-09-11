#' Get reference sex markers for a species/assay/genome build
#'
#' Markers are shipped as flat files under `inst/extdata/markers/` rather
#' than hardcoded in R -- adding a species or genome build should never
#' require touching extractor or classifier code, only adding a file here.
#'
#' @param species one of `"human"`, `"mouse"`.
#' @param assay one of `"rnaseq"`, `"atac"`, `"wgs"`.
#' @param genome_build genome build string (e.g. `"hg38"`, `"mm10"`).
#'   Required for `assay = "atac"` or `"wgs"` (genomic coordinates/contig
#'   sets are build-specific); ignored for `"rnaseq"` (gene symbols are
#'   build-independent, though still species-specific).
#'
#' @return a tibble of reference markers. Column layout depends on assay:
#'   - `rnaseq`: `gene`, `class` (`"female"` or `"male"`)
#'   - `atac`:   `chrom`, `start`, `end`, `class` (`"female"` or `"male"`,
#'      inferred from `chrom`; the bed file is expected to contain only
#'      chrX/chrY regions -- no autosomal control region is used, see
#'      package README)
#'   - `wgs`:    `chrom`, `class` (`"female"`, `"male"`, or `"autosome_control"`)
#'
#' `class` values are `"female"`/`"male"`, not `"x"`/`"y"` -- a marker
#' doesn't have to be X- or Y-linked to be informative for sex
#' classification, so the label describes what it indicates rather than
#' its chromosome.
#'
#' @export
getSexMarkers <- function(species = c("human", "mouse"),
                             assay = c("rnaseq", "atac", "wgs"),
                             genome_build = NULL) {
  species <- match.arg(species)
  assay <- match.arg(assay)

  if (assay %in% c("atac", "wgs") && is.null(genome_build)) {
    stop("genome_build is required for assay = '", assay, "' (e.g. 'hg38', 'mm10')",
         call. = FALSE)
  }

  marker_dir <- system.file("extdata", "markers", package = "seq2sex")

  fname <- switch(assay,
    rnaseq = paste0(species, "_rnaseq.tsv"),
    atac   = paste0(species, "_atac_", genome_build, ".bed"),
    wgs    = paste0(species, "_wgs_", genome_build, ".tsv")
  )
  path <- file.path(marker_dir, fname)

  if (!file.exists(path)) {
    available <- list.files(marker_dir)
    stop(
      "No marker reference found at '", path, "'.\n",
      "Available marker files: ", paste(available, collapse = ", "), "\n",
      "To add support for this species/assay/build, add a file in that ",
      "format to inst/extdata/markers/ -- no code changes needed.",
      call. = FALSE
    )
  }

  if (assay == "atac") {
    bed <- utils::read.delim(path, header = FALSE,
                              col.names = c("chrom", "start", "end"),
                              colClasses = c("character", "integer", "integer"))
    bed$class <- dplyr::case_when(
      bed$chrom == "chrX" ~ "female",
      bed$chrom == "chrY" ~ "male",
      TRUE ~ NA_character_
    )
    if (anyNA(bed$class)) {
      stop(
        "'", path, "' contains chrom(s) other than chrX/chrY: ",
        paste(unique(bed$chrom[is.na(bed$class)]), collapse = ", "), ".\n",
        "ATAC markers are expected to be chrX/chrY regions only (no ",
        "autosomal control region) -- see package README for why.",
        call. = FALSE
      )
    }
    tibble::as_tibble(bed)
  } else {
    tibble::as_tibble(utils::read.delim(path, colClasses = "character"))
  }
}
