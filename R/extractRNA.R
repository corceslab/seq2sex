#' Extract RNA data
#'
#' Extracts male-associated/female-associated gene-expression signal from 
#' RNA-seq / snRNA-seq data.
#'
#' @param object An object of class `Seurat`, `SingleCellExperiment`, or a
#'   plain feature (gene) x sample/cell matrix of **raw counts** (base
#'   `matrix`, `dgCMatrix`, or a BPCells `IterableMatrix` -- all three work
#'   the same way, see Details). Type is detected via `methods::is()`.
#' @param markers a markers tibble from `getSexMarkers(assay = "RNA", ...)`.
#' @param replicate_labels For `Seurat`/`SingleCellExperiment` objects: either
#'   a single metadata column name, or a vector of length `ncol(object)`.
#'   For a plain matrix: a vector of length `ncol(object)` assigning each
#'   column to a pseudobulk replicate.
#' @param use_assay For `Seurat`/`SingleCellExperiment` objects, which assay
#'   to pull counts from. Default `NULL` uses the active assay (Seurat) or
#'   the `"counts"` assay (SingleCellExperiment).
#' @param use_layer For `Seurat` objects only, which layer (formerly
#'   "slot") to pull counts from. Default `NULL` uses `"counts"`. Works
#'   whether that layer is a plain matrix or a BPCells-backed
#'   `IterableMatrix` (Seurat v5 assays can be backed by either).
#' @param min_cells minimum cells per replicate to trust a score. Default
#'   10. Automatically not enforced for bulk data -- see Details.
#' @param min_library_size minimum total counts (across every gene, not
#'   just markers) per replicate to trust a score -- the RNA-seq analogue
#'   of `extractATAC()`'s `min_total_signal`. Default 0 (off). Unlike
#'   `min_cells`, this applies equally to bulk and single-cell data, since
#'   "how much sequencing depth does this replicate have" is meaningful
#'   either way.
#' @param min_male_genes,min_female_genes **Dataset-wide presence** checks,
#'   not per-sample -- see Details. Minimum number of male-associated (or
#'   female-associated) marker genes that must be present as measured
#'   features (rows) in `object` at all -- nothing to do with expression
#'   values, purely whether the gene symbols exist. Defaults 2 and 1. If
#'   not met, this errors immediately: there is no signal to compute for
#'   that class on any sample without at least this many of its marker
#'   genes present.
#' @param min_total_genes_present **Per-sample expression** gate, distinct
#'   from `min_male_genes`/`min_female_genes` above -- see Details. Minimum
#'   number of marker genes (male- and female-associated combined) with
#'   nonzero expression required in a given sample to trust its score.
#'   Default 1. A sample that fails this is not dropped or skipped -- it's
#'   labeled `"insufficient_evidence"` by `classifySex()` rather than a
#'   confident `"M"`/`"F"`/`"ambiguous"` call.
#'
#' @return a tibble: `sample` (replicate/column name), `male_signal`,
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
#' **Two different marker-presence checks, answering different questions.**
#' `min_male_genes`/`min_female_genes` and `min_total_genes_present` sound
#' similar but are checking entirely different things -- presence of a gene
#' as a row vs. expression of that gene in a particular sample:
#' \itemize{
#'   \item `min_male_genes`/`min_female_genes` ask whether these marker genes
#'   exist as measured features in this object. If too few male- (or female-)
#'   associated marker genes are present as rows at all, stops immediately
#'   with an error.
#'   \item `min_total_genes_present` asks whether a specific sample shows 
#'   enough expression of marker genes (from either class combined) to be 
#'   reliably called. Failing this doesn't stop anything or
#'   skip the sample -- computation proceeds normally, and the only
#'   effect is that `classifySex()` labels that sample's `predicted_sex` as
#'   `"insufficient_evidence"` instead of `"M"`/`"F"`/`"ambiguous"`.
#' }
#'
#' @export
extractRNA <- function(object,
                       markers,
                       replicate_labels = NULL,
                       use_assay = NULL,
                       use_layer = NULL,
                       min_cells = 10,
                       min_library_size = 0,
                       min_male_genes = 2,
                       min_female_genes = 1,
                       min_total_genes_present = 1) {
  .getMatrix(object, markers = markers, replicate_labels = replicate_labels,
             use_assay = use_assay, use_layer = use_layer, min_cells = min_cells,
             min_library_size = min_library_size, min_male_genes = min_male_genes,
             min_female_genes = min_female_genes, min_total_genes_present = min_total_genes_present)
}
