#' Extract RNA signal
#'
#' Pseudobulks an RNA-seq or single-cell/single-nucleus RNA-seq object by
#' replicate and returns the male- and female-associated marker signal (in
#' CPM) of each replicate.
#'
#' @param object the raw counts, as one of:
#'   \itemize{
#'     \item a `Seurat`, `SingleCellExperiment` or `SummarizedExperiment`
#'     object (including a DESeq2 `DESeqDataSet`), with counts in memory or
#'     on disk with BPCells;
#'     \item a MarchR project: the RNA counts of each dataset (`use_assay`,
#'     default `"GeneExpressionMatrix"`), with genes matched by symbol
#'     through the project's gene annotation;
#'     \item a plain feature (gene) x cell/replicate matrix (base `matrix`,
#'     `dgCMatrix` or BPCells `IterableMatrix`);
#'     \item the path to a file or folder: a Cell Ranger matrix folder
#'     (`filtered_feature_bc_matrix`, or the `outs` folder holding it) or
#'     `.h5` file, read as one replicate; or a count file from STAR
#'     (`ReadsPerGene.out.tab`), featureCounts, HTSeq, RSEM
#'     (`genes.results`), Salmon (`quant.sf`, `quant.genes.sf`) or kallisto
#'     (`abundance.tsv`), or a table with gene columns and one count column
#'     per sample (e.g. nf-core/rnaseq `salmon.merged.gene_counts.tsv`). See
#'     Details.
#'   }
#' @param markers a markers tibble from `getSexMarkers(assay = "RNA", ...)`.
#' @param replicate_labels which replicate each column belongs to. For
#'   `Seurat`/`SingleCellExperiment`/`SummarizedExperiment`: a metadata
#'   column name, or a vector of length `ncol(object)`. For a plain matrix: a
#'   vector of length `ncol(object)`. Required for cell-level data, except
#'   with `n_cells_per_replicate`, where it defaults to `colnames(object)`.
#'   For a `SummarizedExperiment` that is not a `SingleCellExperiment` (bulk
#'   samples), it defaults to `colnames(object)`. For a MarchR project: a
#'   cell metadata column name; default: one replicate per dataset. For a path: optional; by
#'   default the sample name comes from the file or folder name (the
#'   column names for a table with several samples). One value renames a
#'   single sample; for a Cell Ranger folder or file, a vector with one value
#'   per cell barcode splits it into replicates.
#' @param use_assay for `Seurat`/`SingleCellExperiment`: the assay to read
#'   counts from. Default `NULL` uses the active assay (Seurat) or
#'   `"counts"` (SingleCellExperiment).
#' @param use_layer for `Seurat` only: the layer (formerly "slot") to read
#'   counts from. Default `NULL` uses `"counts"`.
#' @param min_cells minimum number of cells in a replicate. Default 10. Not
#'   applied to bulk data; see Details.
#' @param min_total_signal minimum total counts in a replicate, summed over
#'   every gene (not only markers). Default 0 (off).
#' @param min_male_markers_in_dataset,min_female_markers_in_dataset minimum
#'   number of male and female marker genes that must be present as features
#'   (rows) in `object`. Defaults 2 and 1. See Details for a class with no
#'   marker present.
#' @param min_markers_in_replicate minimum number of marker genes (male and
#'   female combined) with nonzero counts in a replicate. Default 1. Not
#'   applied when a whole marker class is absent.
#' @param n_cells_per_replicate optional, for an `object` whose columns are
#'   **already pseudobulks**: the number of cells behind each column. A
#'   numeric vector with one value per column (named by column, or in column
#'   order), or for `Seurat`/`SingleCellExperiment` a metadata column name.
#'   `NA` marks a bulk column with no cell count. When given, `min_cells` is
#'   checked against these counts (summed per replicate if `replicate_labels`
#'   pools columns; a replicate containing an `NA` column is not checked)
#'   instead of the number of columns, and `replicate_labels` defaults to
#'   `colnames(object)`. Default `NULL` counts each column as one cell.
#'
#' @return a tibble with one row per replicate: `replicate`, `male_signal`
#'   and `female_signal` (mean CPM over the marker genes of that class
#'   present as features; 0 for an absent class), `n_cells`,
#'   `library_size` (total counts), `n_male_genes_present`,
#'   `n_female_genes_present`, `n_total_genes_present` (marker genes with
#'   nonzero counts), `n_male_genes_measured`, `n_female_genes_measured`
#'   (marker genes present as features), `evidence_ok` (all minimums met) and
#'   `absent_marker_class` (`NA`, or `"male"`/`"female"` if no marker of that
#'   class is a feature of `object`; see Details).
#'
#' @details
#' **Bulk and single-cell input.** There is one code path for both. For a
#' bulk matrix, pass `replicate_labels = colnames(object)` so each replicate
#' is one column. For a cell matrix, pass one label per cell (e.g. donor ID)
#' to pseudobulk.
#'
#' **`min_cells` and bulk data.** When every replicate is exactly one column
#' (the bulk case), `n_cells` is 1 everywhere and `min_cells` is not
#' applied. For a matrix whose columns are pseudobulks you built yourself
#' (e.g. streamed from a file too large to load), pass
#' `n_cells_per_replicate` so the check still applies. Such a pseudobulk may
#' hold only the marker genes plus one row with the rest of each column's
#' counts (e.g. `"__other__"`), which keeps the CPM exact.
#'
#' **Single-sex datasets.** If *no* marker of one class is a feature of
#' `object` (e.g. no Y-linked genes in an all-female dataset), that class's
#' signal is set to 0 with a warning, instead of an error. `predictSex()`
#' then calls sex from the other class alone (see its `male_threshold`).
#' This is valid when the genes are truly unexpressed (a single-sex dataset
#' whose zero-count genes were dropped) or missing from the species' gene
#' models. If they are missing because of a gene symbol or species mismatch,
#' or feature filtering, the calls will be wrong. If *both* classes are
#' absent, it stops. Fewer markers than `min_male_markers_in_dataset` or
#' `min_female_markers_in_dataset` also stops, except that with the female
#' markers absent one male marker is accepted (with a warning).
#'
#' **Files.** A Cell Ranger folder or `.h5` file is read as one replicate
#' (gene expression features only; rows named by gene symbol), and its cells
#' count toward `min_cells`. A count file is read as bulk samples, one per
#' count column. STAR files give three count columns (unstranded and each
#' strand); the one with the most reads is used. Salmon and kallisto count
#' transcripts: their names must carry the gene (GENCODE-style names, e.g.
#' `ENST...|ENSG...|...|XIST|...`), or use Salmon's `quant.genes.sf`. Reading
#' an `.h5` file needs the `hdf5r` package. For an aligned BAM or CRAM file,
#' use `extractRNABam()`.
#'
#' **Zero counts.** If every marker gene present has zero counts in every
#' replicate, it stops. If all markers of one class are zero in every
#' replicate (with at least two replicates), it warns: expected in a
#' single-sex cohort, but also a sign that the genes were removed from the
#' data.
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
  if (is.character(object) && length(object) == 1) {
    rd <- .readRNAFile(object)
    if (is.null(replicate_labels)) {
      replicate_labels <- rd$replicate_labels
    } else if (length(replicate_labels) == 1) {
      if (rd$kind == "bulk" && ncol(rd$counts) > 1) {
        stop(object, " holds ", ncol(rd$counts), " samples, so replicate_labels needs one value per sample ",
             "(or none, to use the column names).", call. = FALSE)
      }
      replicate_labels <- rep(replicate_labels, ncol(rd$counts))
    }
    object <- rd$counts
  }
  .getMatrix(object, markers = markers, replicate_labels = replicate_labels,
             use_assay = use_assay, use_layer = use_layer, min_cells = min_cells,
             min_total_signal = min_total_signal, min_male_markers_in_dataset = min_male_markers_in_dataset,
             min_female_markers_in_dataset = min_female_markers_in_dataset,
             min_markers_in_replicate = min_markers_in_replicate, n_cells = n_cells_per_replicate)
}
