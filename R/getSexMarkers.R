#' Get the shipped sex markers for a species, assay and genome build
#'
#' Reads the marker file for `species` and `assay` from the folder
#' `system.file("extdata", "markers", package = "seq2sex")`
#' (`<species>_RNA.tsv`, `<species>_RNA_<genome_build>.bed`,
#' `<species>_ATAC_<genome_build>.bed` or `<species>_WGS.tsv`). Stops with
#' the list of available files if there is no file for the combination. To
#' use other genes, regions, species or genome builds, give both
#' `female_markers` and `male_markers` to `predictSex()`.
#'
#' @param assay one of `"RNA"`, `"ATAC"`, `"WGS"`.
#' @inheritParams predictSex
#'
#' @return a tibble of markers. The columns depend on `assay`:
#'   - `RNA` with a `genome_build` (for BAM input): `chrom`, `start`, `end`,
#'     `class` and `gene`, one row per gene (two rows for a gene annotated at
#'     two places). Builds: human hg38, hg19; mouse mm10, mm39; chimp
#'     panTro6; macaque rheMac10; marmoset calJac4; rat rn7, rn6.
#'   - `RNA` without a `genome_build`: `gene`, `class` (`"female"` or `"male"`) and `aliases`: other
#'     feature names of the same gene, separated by `";"` (Ensembl gene IDs,
#'     and NCBI `LOC` IDs where a gene model has no symbol). A marker whose
#'     own name is not a feature in the data is matched through its first
#'     alias that is (an Ensembl ID also matches a versioned feature, e.g.
#'     `ENSG00000229807.13`) and is reported under the marker name.
#'   - `ATAC`: `chrom`, `start`, `end`, `class` (`"female"` or `"male"`).
#'   - `WGS`: `chrom`, `class` (`"female"` or `"male"`).
#'
#' @examples
#' getSexMarkers(species = "human", assay = "RNA")
#' getSexMarkers(species = "mouse", assay = "ATAC", genome_build = "mm39")
#' getSexMarkers(species = "human", assay = "RNA", genome_build = "hg38")
#'
#' @export
getSexMarkers <- function(species = c("human", "mouse", "chimp", "macaque",
                                       "marmoset", "rat"),
                             assay = c("RNA", "ATAC", "WGS"),
                             genome_build = NULL) {
  species <- match.arg(species)
  assay <- match.arg(assay)

  if (assay == "ATAC" && is.null(genome_build)) {
    stop("genome_build is required for assay = 'ATAC' (e.g. 'hg38', 'hg19', 'mm10', 'mm39')",
         call. = FALSE)
  }

  marker_dir <- system.file("extdata", "markers", package = "seq2sex")

  fname <- switch(assay,
    RNA  = if (is.null(genome_build)) paste0(species, "_RNA.tsv") else paste0(species, "_RNA_", genome_build, ".bed"),
    ATAC = paste0(species, "_ATAC_", genome_build, ".bed"),
    WGS  = paste0(species, "_WGS.tsv")
  )
  path <- file.path(marker_dir, fname)

  if (!file.exists(path)) {
    available <- list.files(marker_dir, pattern = "\\.(tsv|bed)$")
    stop(
      "No marker reference found at '", path, "'.\n",
      "Available marker files: ", paste(available, collapse = ", "), "\n",
      "To use other markers, give both female_markers and male_markers to predictSex().",
      call. = FALSE
    )
  }

  if (assay == "RNA" && !is.null(genome_build)) {
    bed <- utils::read.delim(path, header = FALSE,
                             col.names = c("chrom", "start", "end", "class", "gene"),
                             colClasses = c("character", "numeric", "numeric", "character", "character"))
    tibble::as_tibble(bed)
  } else if (assay == "ATAC") {
    bed <- utils::read.delim(path, header = FALSE,
                              col.names = c("chrom", "start", "end", "class"),
                              colClasses = c("character", "integer", "integer", "character"))
    out <- tibble::as_tibble(bed)
    # Read by extractATACMatrix() for a call from chrX alone (matrices without chrY)
    attr(out, "species") <- species
    out
  } else {
    tibble::as_tibble(utils::read.delim(path, colClasses = "character", na.strings = ""))
  }
}
