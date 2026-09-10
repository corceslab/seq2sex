#' Extract Y/X gene-expression signal from RNA-seq / snRNA-seq data
#'
#' Generalizes the pseudobulking + CPM logic from
#' `sex_detection_permuteAD.R`, aligned with the conventions used in
#' `getPseudobulk()` (permuteDE) and `.getMatrix()` (CHOIR): object type is
#' detected automatically rather than passed as an explicit format string,
#' and there is no separate "bulk" vs "single-cell" matrix type -- see
#' Details.
#'
#' @param object An object of class `Seurat`, `SingleCellExperiment`, or a
#'   plain feature (gene) x sample/cell matrix of **raw counts** (base
#'   `matrix`, `dgCMatrix`, or a BPCells `IterableMatrix` -- all three work
#'   the same way, see Details). Type is detected via `methods::is()`.
#' @param markers a markers tibble from `getSexMarkers(assay = "rnaseq", ...)`.
#' @param replicate_col For `Seurat`/`SingleCellExperiment` objects: either
#'   a single metadata column name, or a vector of length `ncol(object)`.
#'   For a plain matrix: a vector of length `ncol(object)` assigning each
#'   column to a pseudobulk replicate. There is deliberately no separate
#'   bulk-matrix mode -- see Details.
#' @param use_assay For `Seurat`/`SingleCellExperiment` objects, which assay
#'   to pull counts from. Default `NULL` uses the active assay (Seurat) or
#'   the `"counts"` assay (SingleCellExperiment).
#' @param use_layer For `Seurat` objects only, which layer (formerly
#'   "slot") to pull counts from. Default `NULL` uses `"counts"`. Works
#'   whether that layer is a plain matrix or a BPCells-backed
#'   `IterableMatrix` (Seurat v5 assays can be backed by either).
#' @param min_nuclei minimum cells per replicate to trust a score (no
#'   effect when replicate_col is already 1:1 with columns, i.e. a bulk
#'   matrix). Default 10, matching `sex_detection_permuteAD.R`.
#' @param min_y_genes minimum number of Y-linked markers with detectable
#'   (nonzero) expression required to trust a score. Default 2.
#' @param min_x_genes as above for X-linked markers. Default 1.
#'
#' @return a tibble: `sample` (replicate/column name), `y_signal`,
#'   `x_signal` (mean CPM across detected marker genes), `n_nuclei` (NA for
#'   bulk), `n_y_genes_present`, `n_x_genes_present`, `evidence_ok`.
#'
#' @details
#' **No bulk_matrix/cell_matrix distinction.** A raw feature x sample
#' matrix and a raw feature x cell matrix are typically the same R class --
#' there's nothing on the object to distinguish them, so seq2sex doesn't
#' try to. Both go through `.pseudobulkMatrix()` (in `HelperUtils.R`),
#' which groups columns by `replicate_col` and sums counts within each
#' group. For an already-bulk matrix, pass `replicate_col = colnames(object)`
#' and the grouping is a no-op (every group has exactly one member); for a
#' cell matrix, pass a many-to-one mapping (e.g. donor ID per cell) and it
#' actually pseudobulks. This mirrors how `getPseudobulk()` in permuteDE
#' handles the same distinction -- through `replicate_labels`, not a
#' separate input type.
#'
#' **BPCells support.** A BPCells `IterableMatrix` needs no special
#' handling here -- like in permuteDE, it's just the generic matrix
#' fallback. What makes it practical rather than merely "not blocked":
#' `.pseudobulkMatrix()` computes library size from the *full* matrix
#' first (a cheap column-sum reduction that BPCells implements natively),
#' then subsets down to the handful of marker genes *before* the
#' expensive aggregation-by-replicate multiply. permuteDE's own
#' `getPseudobulk()` can't do this subsetting trick -- differential
#' expression needs every gene -- so it instead manages memory via row
#' chunking and forces sequential (non-parallel) processing for on-disk
#' matrices. Sex prediction only ever needs ~10 genes, so the aggregation
#' step here never touches the full feature set at all, on any backend.
#'
#' **SingleCellExperiment** is fully supported, matching how both sibling
#' packages treat it as first-class alongside Seurat.
#'
#' @export
extractRNA <- function(object,
                        markers,
                        replicate_col = NULL,
                        use_assay = NULL,
                        use_layer = NULL,
                        min_nuclei = 10,
                        min_y_genes = 2,
                        min_x_genes = 1) {
  .getMatrix(object, markers = markers, replicate_col = replicate_col,
             use_assay = use_assay, use_layer = use_layer, min_nuclei = min_nuclei,
             min_y_genes = min_y_genes, min_x_genes = min_x_genes)
}
