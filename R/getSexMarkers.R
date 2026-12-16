#' Get reference sex markers for a species/assay/genome build
#'
#' Default markers are shipped as flat files under `inst/extdata/markers/`.
#'
#' @param assay one of `"RNA"`, `"ATAC"`, `"WGS"`.
#' @inheritParams predictSex
#'
#' @return a tibble of reference markers. Column layout depends on assay:
#'   - `RNA`:  `gene`, `class` (`"female"` or `"male"`), and `aliases`:
#'     other feature names of the same gene, `";"`-separated (the gene's
#'     Ensembl gene IDs, and NCBI `LOC` IDs where a gene model has no symbol).
#'     A marker whose own name is not a feature in the data is matched through
#'     its first alias that is (an Ensembl ID also matches a versioned feature,
#'     e.g. `ENSG00000229807.13`), and reported under the marker name.
#'   - `ATAC`: `chrom`, `start`, `end`, `class` (`"female"` or `"male"`)
#'   - `WGS`:  `chrom`, `class` (`"female"` or `"male"`)
#'
#' @export
getSexMarkers <- function(species = c("human", "mouse", "chimp", "macaque",
                                       "marmoset", "rat"),
                             assay = c("RNA", "ATAC", "WGS"),
                             genome_build = NULL) {
  .stopUnsupportedSpecies(species)
  species <- match.arg(species)
  assay <- match.arg(assay)

  if (assay == "ATAC" && is.null(genome_build)) {
    stop("genome_build is required for assay = 'ATAC' (e.g. 'hg38', 'mm10', 'mm39')",
         call. = FALSE)
  }

  marker_dir <- system.file("extdata", "markers", package = "seq2sex")

  fname <- switch(assay,
    RNA  = paste0(species, "_RNA.tsv"),
    ATAC = paste0(species, "_ATAC_", genome_build, ".bed"),
    WGS  = paste0(species, "_WGS.tsv")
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

  if (assay == "ATAC") {
    bed <- utils::read.delim(path, header = FALSE,
                              col.names = c("chrom", "start", "end", "class"),
                              colClasses = c("character", "integer", "integer", "character"))
    tibble::as_tibble(bed)
  } else {
    m <- tibble::as_tibble(utils::read.delim(path, colClasses = "character", na.strings = ""))
    if ("aliases" %in% names(m)) m$aliases[is.na(m$aliases)] <- NA_character_
    m
  }
}
