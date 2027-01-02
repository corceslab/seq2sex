#' Get the shipped sex markers for a species, modality and genome build
#'
#' Reads the marker file for `species` and `modality` from
#' `system.file("extdata", "markers", package = "seq2sex")`. Stops, listing
#' the available files, if there is none for the combination. For other
#' genes, regions, species or builds, give both `female_markers` and
#' `male_markers` to [predictSex()].
#'
#' @param modality one of `"RNA"`, `"ATAC"`, `"WGS"`.
#' @inheritParams predictSex
#'
#' @return a tibble of markers. The columns depend on `modality`:
#'   - `RNA` without `genome_build`: `gene`, `class` (`"female"` or `"male"`)
#'     and `aliases`, other names of the gene separated by `";"` (Ensembl IDs,
#'     and NCBI `LOC` IDs where a gene has no symbol). A marker missing from
#'     the data is matched through its first alias that is present (Ensembl
#'     IDs also match versioned IDs such as `ENSG00000229807.13`) and is
#'     reported under the marker name.
#'   - `RNA` with `genome_build` (for BAM input): `chrom`, `start`, `end`,
#'     `class` and `gene`, one row per gene locus. Builds: human hg38, hg19;
#'     mouse mm10, mm39; chimp panTro6; macaque rheMac10; marmoset calJac4;
#'     rat rn7, rn6.
#'   - `ATAC`: `chrom`, `start`, `end`, `class` (`"female"` or `"male"`)
#'     and `name`, a short label for the region (the promoter's gene, such as
#'     `"DDX3Y"`, or `"FIRRE_3"`), used by [plotMarkers()]. Your own regions without a name are labeled
#'     by their coordinates (`chrX:73850473-73852983`).
#'   - `WGS`: `chrom`, `class` (`"female"` or `"male"`).
#'
#' @examples
#' getSexMarkers(species = "human", modality = "RNA")
#' getSexMarkers(species = "mouse", modality = "ATAC", genome_build = "mm39")
#' getSexMarkers(species = "human", modality = "RNA", genome_build = "hg38")
#'
#' @export
getSexMarkers <- function(species = c("human", "mouse", "chimp", "macaque",
                                       "marmoset", "rat"),
                          modality = c("RNA", "ATAC", "WGS"),
                          genome_build = NULL) {
  species <- match.arg(species)
  modality <- match.arg(modality)
  assay <- modality

  if (assay == "ATAC" && is.null(genome_build)) {
    stop("genome_build is required for modality = 'ATAC' (e.g. 'hg38', 'hg19', 'mm10', 'mm39')",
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
    bed <- utils::read.delim(path, header = FALSE, colClasses = "character")
    out <- tibble::tibble(chrom = bed[[1]], start = as.integer(bed[[2]]), end = as.integer(bed[[3]]),
                          class = bed[[4]])
    if (ncol(bed) >= 5) out$name <- bed[[5]]
    # Read by extractATACMatrix() for a call from chrX alone (matrices without chrY)
    attr(out, "species") <- species
    out
  } else {
    tibble::as_tibble(utils::read.delim(path, colClasses = "character", na.strings = ""))
  }
}
