#' Get reference sex markers for a species/assay/genome build
#'
#' Default markers are shipped as flat files under `inst/extdata/markers/`.
#'
#' @param species one of `"human"`, `"mouse"`.
#' @param assay one of `"RNA"`, `"ATAC"`, `"WGS"`.
#' @param genome_build genome build string (e.g. `"hg38"`, `"mm10"`).
#'   Required for `assay = "ATAC"` or `"WGS"` (genomic coordinates/contig
#'   sets are build-specific); ignored for `"RNA"` (gene symbols are
#'   build-independent, though still species-specific).
#'
#' @return a tibble of reference markers. Column layout depends on assay:
#'   - `RNA`:  `gene`, `class` (`"female"` or `"male"`)
#'   - `ATAC`: `chrom`, `start`, `end`, `class` (`"female"` or `"male"`)
#'   - `WGS`:  `chrom`, `class` (`"female"` or `"male"`)
#'
#' @export
getSexMarkers <- function(species = c("human", "mouse"),
                             assay = c("RNA", "ATAC", "WGS"),
                             genome_build = NULL) {
  species <- match.arg(species)
  assay <- match.arg(assay)

  if (assay %in% c("ATAC", "WGS") && is.null(genome_build)) {
    stop("genome_build is required for assay = '", assay, "' (e.g. 'hg38', 'mm10')",
         call. = FALSE)
  }

  marker_dir <- system.file("extdata", "markers", package = "seq2sex")

  fname <- switch(assay,
    RNA  = paste0(species, "_RNA.tsv"),
    ATAC = paste0(species, "_ATAC_", genome_build, ".bed"),
    WGS  = paste0(species, "_WGS_", genome_build, ".tsv")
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
    tibble::as_tibble(utils::read.delim(path, colClasses = "character"))
  }
}
