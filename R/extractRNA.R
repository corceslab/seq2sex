#' Extract RNA data
#'
#' Extracts male-associated/female-associated gene-expression signal from RNA-seq / snRNA-seq data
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
#' @param min_cells minimum cells per replicate to trust a score. Default
#'   10. **Automatically not enforced for bulk data** -- see Details; there's 
#'   no need to override this yourself just because your input is bulk.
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
#' **No bulk_matrix/cell_matrix distinction.** A raw feature x sample
#' matrix and a raw feature x cell matrix are typically the same R class --
#' there's nothing on the object to distinguish them, so seq2sex doesn't
#' try to. Both go through `.pseudobulkMatrix()` (in `HelperUtils.R`),
#' which groups columns by `replicate_col` and sums counts within each
#' group. For an already-bulk matrix, pass `replicate_col = colnames(object)`
#' and the grouping is a no-op (every group has exactly one member); for a
#' cell matrix, pass a many-to-one mapping (e.g. donor ID per cell) and it
#' actually pseudobulks.
#'
#' **`min_cells` and bulk data.** When every replicate has exactly one
#' column mapped to it (the bulk case above), `n_cells` is 1 everywhere --
#' there's no meaningful sense in which a directly-sequenced bulk sample
#' has "too few cells." Rather than requiring you to remember to override
#' `min_cells` every time your input happens to be bulk, `extractRNA()`
#' detects this automatically (every replicate having exactly 1 column
#' mapped to it) and skips the `min_cells` gate entirely in that case. It
#' only applies once real many-to-one aggregation has happened for at
#' least one replicate. If your evidence-gating needs for bulk data still
#' depend on depth, use `min_library_size` instead -- that gate is never
#' skipped, since it's meaningful regardless of input granularity.
#'
#' **Two different marker-presence checks, answering different questions.**
#' `min_male_genes`/`min_female_genes` and `min_total_genes_present` sound
#' similar but are checking entirely different things -- presence of a gene
#' as a row vs. expression of that gene in a particular sample:
#' \itemize{
#'   \item `min_male_genes`/`min_female_genes` ask "do these marker genes
#'     even EXIST as measured features in this object?" -- a structural
#'     question, checked once across the whole dataset, that has nothing
#'     to do with expression values. If too few male- (or female-)
#'     associated marker genes are present as rows at all, there's no way
#'     to compute that signal for ANY sample, so this stops immediately
#'     with an error rather than proceeding with a signal that can't
#'     exist. This can't be affected by whether a dataset happens to be
#'     single-sex -- a real gene symbol is either a row in your matrix or
#'     it isn't, independent of what values it holds.
#'   \item `min_total_genes_present` asks "given that the marker genes DO
#'     exist as rows, does THIS SPECIFIC SAMPLE show enough expression of
#'     them (from either class combined) to trust its own call?" --
#'     checked per sample, and does NOT require expression from both
#'     classes independently. A sample with two male markers expressed and
#'     zero female markers expressed passes this fine (that's exactly the
#'     expected pattern for a confidently male sample) -- it only fails a
#'     sample with near-total expression dropout across the marker genes,
#'     regardless of which class. Failing this doesn't stop anything or
#'     skip the sample -- computation proceeds normally, and the only
#'     effect is that `classifySex()` labels that sample's `sex` as
#'     `"insufficient_evidence"` instead of `"M"`/`"F"`/`"ambiguous"`.
#' }
#' An earlier version of this conflated the two: a single per-sample check
#' required detectable expression from both classes, which meant every
#' sample in a single-sex dataset failed evidence gating by construction,
#' even when the calls themselves were unambiguous. Splitting "do the
#' genes exist" (dataset-wide, hard stop) from "does this sample express
#' them" (per-sample, soft label) fixes that: a genuinely single-sex
#' dataset, where the marker genes are still present as measured features
#' just not expressed for the absent sex, now proceeds normally with no
#' error and no per-sample penalty.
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
                        min_cells = 10,
                        min_library_size = 0,
                        min_male_genes = 2,
                        min_female_genes = 1,
                        min_total_genes_present = 1) {
  .getMatrix(object, markers = markers, replicate_col = replicate_col,
             use_assay = use_assay, use_layer = use_layer, min_cells = min_cells,
             min_library_size = min_library_size, min_male_genes = min_male_genes,
             min_female_genes = min_female_genes, min_total_genes_present = min_total_genes_present)
}
