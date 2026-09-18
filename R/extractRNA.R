#' Extract RNA data
#'
#' Extracts male-associated/female-associated gene-expression signal from 
#' RNA-seq / snRNA-seq data.
#'
#' @param object An object of class `Seurat`, `SingleCellExperiment`, or a
#'   plain feature (gene) x replicate/cell matrix of **raw counts** (base
#'   `matrix`, `dgCMatrix`, or a BPCells `IterableMatrix`.
#' @param markers a markers tibble from `getSexMarkers(assay = "RNA", ...)`.
#' @param replicate_labels For `Seurat`/`SingleCellExperiment` objects: either
#'   a single metadata column name, or a vector of length `ncol(object)`.
#'   For a plain matrix: a vector of length `ncol(object)` assigning each
#'   column to a pseudobulk replicate.
#' @param use_assay For `Seurat`/`SingleCellExperiment` objects, which assay
#'   to pull counts from. Default `NULL` uses the active assay (Seurat) or
#'   the `"counts"` assay (SingleCellExperiment).
#' @param use_layer For `Seurat` objects only, which layer (formerly
#'   "slot") to pull counts from. Default `NULL` uses `"counts"`.
#' @param min_cells minimum cells per replicate to trust a score. Default
#'   10. Automatically not enforced for bulk data -- see Details.
#' @param min_total_signal minimum total counts (across every gene, not
#'   just markers) per replicate to trust a score -- the RNA-seq analogue
#'   of `extractATAC()`'s own `min_total_signal`, sharing its name.
#'   Default 0 (off).
#' @param min_male_markers_in_dataset,min_female_markers_in_dataset
#'   **Dataset-wide presence** checks, not per-replicate. Minimum number of
#'   male-associated (or female-associated) marker genes that must be
#'   present as measured features (rows) in `object` at all -- nothing to
#'   do with expression values, purely whether the gene symbols exist.
#'   Defaults 2 and 1. If not met, this errors immediately: there is no
#'   signal to compute for that class on any replicate without at least
#'   this many of its marker genes present. Shares its name with
#'   `extractATAC()`'s analogous per-replicate region-detection check,
#'   though the two aren't computed the same way (dataset-wide presence
#'   here vs. per-replicate detection there).
#' @param min_markers_in_replicate **Per-replicate expression** gate, distinct
#'   from `min_male_markers_in_dataset`/`min_female_markers_in_dataset` above.
#'   Minimum number of marker genes (male- and female-associated combined)
#'   with nonzero expression required in a given replicate to trust its
#'   score. Default 1. A replicate that fails this is not dropped or
#'   skipped -- it's labeled `"insufficient_evidence"` by `classifySex()`
#'   rather than a confident `"M"`/`"F"`/`"ambiguous"` call. Also gates
#'   `extractATAC()`, where it defaults to 0 (off) instead.
#'
#' @return a tibble: `replicate` (replicate/column name), `male_signal`,
#'   `female_signal` (mean CPM across detected marker genes), `n_cells`,
#'   `library_size`, `n_male_genes_present`, `n_female_genes_present`,
#'   `n_total_genes_present`, `evidence_ok`.
#'
#' @details
#' **No bulk_matrix/cell_matrix distinction.** For an already-bulk matrix, pass 
#' `replicate_labels = colnames(object)` for every group to have exactly one 
#' member; for a cell matrix, pass a many-to-one mapping (e.g. donor ID per 
#' cell) to pseudobulk.
#'
#' **`min_cells` and bulk data.** When every replicate has exactly one
#' column mapped to it (the bulk case above), `n_cells` is 1 everywhere --
#' the `min_cells` gate is skipped entirely in that case.
#'
#' @export
extractRNA <- function(object,
                       markers,
                       replicate_labels = NULL,
                       use_assay = NULL,
                       use_layer = NULL,
                       min_cells = 10,
                       min_total_signal = 0,
                       min_male_markers_in_dataset = 2,
                       min_female_markers_in_dataset = 1,
                       min_markers_in_replicate = 1) {
  .getMatrix(object, markers = markers, replicate_labels = replicate_labels,
             use_assay = use_assay, use_layer = use_layer, min_cells = min_cells,
             min_total_signal = min_total_signal, min_male_markers_in_dataset = min_male_markers_in_dataset,
             min_female_markers_in_dataset = min_female_markers_in_dataset,
             min_markers_in_replicate = min_markers_in_replicate)
}
