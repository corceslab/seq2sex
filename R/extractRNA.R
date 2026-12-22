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
#'     per replicate (e.g. nf-core/rnaseq `salmon.merged.gene_counts.tsv`). See
#'     Details.
#'   }
#' @param markers a markers tibble from `getSexMarkers(assay = "RNA", ...)`.
#' @param replicate_labels which replicate each column belongs to. For
#'   `Seurat`/`SingleCellExperiment`/`SummarizedExperiment`: a metadata
#'   column name, or a vector of length `ncol(object)`. For a plain matrix: a
#'   vector of length `ncol(object)` (for a matrix that already has one
#'   column per replicate, `colnames(object)`). Required for cell-level
#'   data. For a `SummarizedExperiment` that is not a `SingleCellExperiment`
#'   (bulk data), it defaults to `colnames(object)`. For a MarchR project: a
#'   cell metadata column name; default: one replicate per dataset. For a
#'   path: optional; by default the replicate name comes from the file or
#'   folder name (the column names for a table with several replicates). One
#'   value renames a single replicate; for a Cell Ranger folder or file, a
#'   vector with one value
#'   per cell barcode splits it into replicates. Columns (cells) whose label
#'   is `NA` are left out, with a message giving their number.
#' @param use_assay for `Seurat`/`SingleCellExperiment`/`SummarizedExperiment`:
#'   the assay to read counts from. Default `NULL` uses the active assay
#'   (Seurat) or the `"counts"` assay (it stops if there is none, listing the
#'   assays, so that normalized values are never read by mistake).
#' @param use_layer for `Seurat` only: the layer (formerly "slot") to read
#'   counts from. Default `NULL` uses `"counts"`. Counts split over several
#'   layers (`counts.1`, `counts.2`, ..., e.g. after `split()`) are read
#'   together.
#' @param min_marker_reads_per_replicate minimum number of counts on the marker genes (male
#'   and female together) for a replicate to be called; below it the
#'   replicate has `evidence_ok = FALSE`. Default 20. Not applied when a
#'   whole marker class is absent (see Details).
#'
#' @return a tibble with one row per replicate: `replicate`, `male_signal`
#'   and `female_signal` (mean CPM over the marker genes of that class
#'   present as features; 0 for an absent class), `n_cells` (`NA` for bulk
#'   input), `library_size` (total counts), `marker_reads` (counts on the
#'   marker genes, male and female together), `n_male_genes_present`,
#'   `n_female_genes_present`, `n_total_genes_present` (marker genes with
#'   nonzero counts), `n_male_genes_measured`, `n_female_genes_measured`
#'   (marker genes present as features), `evidence_ok` (`marker_reads` at
#'   least `min_marker_reads_per_replicate`) and
#'   `absent_marker_class` (`NA`, or `"male"`/`"female"` if no marker of that
#'   class is a feature of `object`; see Details).
#'
#' @details
#' **Bulk and single-cell input.** There is one code path for both. For a
#' bulk matrix, pass `replicate_labels = colnames(object)` so each replicate
#' is one column. For a cell matrix, pass one label per cell (e.g. donor ID)
#' to pseudobulk.
#'
#' **Cells.** `n_cells` is the number of columns pooled into each
#' replicate: cells for single-cell input, `NA` for bulk input. It is
#' reported but does not decide whether a replicate is called: the marker
#' counts do. When every replicate is a single column, the columns are taken
#' to be replicates already rather than cells, and `n_cells` is `NA` (with a
#' message). This is the case for a matrix whose columns are pseudobulks
#' built outside seq2sex (e.g. streamed from a file too large to load), given
#' with `replicate_labels = colnames(object)`; it may hold only the marker
#' genes plus one row with the rest of each column's counts (e.g.
#' `"__other__"`), which keeps the CPM exact.
#'
#' **Single marker class.** If *no* marker of one class is a feature of
#' `object` (e.g. no Y-linked genes in an all-female dataset), that class's
#' signal is set to 0 with a warning, instead of an error. `predictSex()`
#' then calls sex from the other class alone (see its `male_threshold`).
#' This is valid when the genes are truly unexpressed (a single-sex dataset
#' whose zero-count genes were dropped) or missing from the species' gene
#' models. If they are missing because of a gene symbol or species mismatch,
#' or feature filtering, the calls will be wrong. If *both* classes are
#' absent, it stops. One marker gene is enough for a class to count as
#' present; when only one of several male genes is present, a warning says
#' that the male signal rests on that one gene. With one
#' class absent, `min_marker_reads_per_replicate` is not
#' applied (a replicate of the absent sex has almost no marker counts);
#' `predictSex()` checks depth instead.
#'
#' **Files.** A Cell Ranger folder or `.h5` file is read as one replicate
#' (gene expression features only; rows named by gene symbol). A count file is read as bulk data, one replicate
#' per count column. STAR files give three count columns (unstranded and each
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
#' @examples
#' data(sample_data)
#' markers <- getSexMarkers(species = "human", assay = "RNA")
#' extractRNA(sample_data, markers, replicate_labels = "replicate")
#'
#' @export
extractRNA <- function(object,
                       markers,
                       replicate_labels = NULL,
                       use_assay = NULL,
                       use_layer = NULL,
                       min_marker_reads_per_replicate = 20) {
  .checkMinMarkerReads(min_marker_reads_per_replicate)
  .getMatrix(object, markers = markers, replicate_labels = replicate_labels,
             use_assay = use_assay, use_layer = use_layer,
             min_marker_reads_per_replicate = min_marker_reads_per_replicate)
}
