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
#'   just markers) per replicate to trust a score. Default 0 (off).
#' @param min_male_markers_in_dataset,min_female_markers_in_dataset
#' Minimum number of marker genes that must be present as measured features 
#' (rows) in `object`. Defaults 2 and 1.
#' @param min_markers_in_replicate Minimum number of marker genes (male- and 
#' female-associated combined) with nonzero expression required in a given 
#' replicate to trust its score. Default 1.
#' @param n_cells_per_replicate optional, for an input whose columns are **already
#'   pseudobulks**: the number of cells behind each column -- a numeric
#'   vector with one value per column (named by column, or in column order),
#'   or for `Seurat`/`SingleCellExperiment` a metadata column name. `NA`
#'   marks a bulk column with no cell count. When given, the `min_cells` gate
#'   uses these counts (summed per replicate if `replicate_labels` pools
#'   columns; a replicate with an `NA` column is not gated) instead of
#'   counting columns, and `replicate_labels` defaults to `colnames(object)`.
#'   Default `NULL` counts columns as cells, as before.
#'
#' @return a tibble: `replicate` (replicate/column name), `male_signal`,
#'   `female_signal` (mean CPM across detected marker genes), `n_cells`,
#'   `library_size`, `n_male_genes_present`, `n_female_genes_present`,
#'   `n_total_genes_present`, `n_male_genes_measured`, `n_female_genes_measured`
#'   (marker genes of each class present as features), `evidence_ok`,
#'   `absent_marker_class` (`NA`, or
#'   `"male"`/`"female"` if no marker of that class exists in the object; see
#'   Details).
#'
#' @details
#' **No bulk_matrix/cell_matrix distinction.** For an already-bulk matrix, pass 
#' `replicate_labels = colnames(object)` for every group to have exactly one 
#' member; for a cell matrix, pass a many-to-one mapping (e.g. donor ID per 
#' cell) to pseudobulk.
#'
#' **`min_cells` and bulk data.** When every replicate has exactly one
#' column mapped to it (the bulk case above), `n_cells` is 1 everywhere --
#' the `min_cells` gate is skipped entirely in that case. For a matrix whose
#' columns are pseudobulks you built yourself (e.g. streamed from a file too
#' large to load), pass `n_cells_per_replicate` so the gate still applies; see
#' that argument. A pseudobulk may hold only the marker genes plus one
#' extra row with the rest of each column's library (e.g. `"__other__"`),
#' which keeps the CPM exact.
#'
#' **Single-sex datasets.** If *none* of the markers for one class are
#' measured features in `object` (e.g. no Y-linked genes in an all-female
#' dataset), that class's signal is set to 0 and a warning is issued, instead
#' of an error. `predictSex()` then calls sex from the other class alone (see
#' its `male_threshold`). This is valid when the genes are really unexpressed
#' (a single-sex dataset whose zero-count genes were dropped) or missing from
#' the species' gene models; a gene symbol/species mismatch or feature
#' filtering would give wrong calls.
#' If *both* classes are entirely absent, an error is raised. Partial absence
#' below `min_male_markers_in_dataset`/`min_female_markers_in_dataset` still
#' errors, except that with the female markers absent one present male marker
#' is accepted (with a warning).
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
                       min_markers_in_replicate = 1,
                       n_cells_per_replicate = NULL) {
  .getMatrix(object, markers = markers, replicate_labels = replicate_labels,
             use_assay = use_assay, use_layer = use_layer, min_cells = min_cells,
             min_total_signal = min_total_signal, min_male_markers_in_dataset = min_male_markers_in_dataset,
             min_female_markers_in_dataset = min_female_markers_in_dataset,
             min_markers_in_replicate = min_markers_in_replicate, n_cells = n_cells_per_replicate)
}
