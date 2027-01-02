#' Extract RNA signal
#'
#' Pseudobulks RNA-seq counts by sample and returns the male- and
#' female-associated marker signal (CPM) of each sample. Most users call it
#' through [predictSex()].
#'
#' @param object raw counts, as one of:
#'   \itemize{
#'     \item a `Seurat`, `SingleCellExperiment` or `SummarizedExperiment`
#'     object (including a `DESeqDataSet`), in memory or on disk (BPCells);
#'     \item a MarchR project (genes matched by symbol);
#'     \item a gene x cell/sample matrix (`matrix`, `dgCMatrix` or BPCells
#'     `IterableMatrix`);
#'     \item a path to Cell Ranger output (matrix folder, `outs` folder or
#'     `.h5`), a count file from STAR, featureCounts, HTSeq, RSEM, Salmon or
#'     kallisto, or a gene x sample count table (e.g. nf-core/rnaseq
#'     `salmon.merged.gene_counts.tsv`).
#'   }
#' @param markers a markers tibble from `getSexMarkers(modality = "RNA", ...)`.
#' @param sample_labels which sample each column belongs to: a metadata
#'   column name, or a vector of length `ncol(object)`. Columns labeled `NA`
#'   are dropped, with a message. Required for cell-level data. Defaults:
#'   `colnames(object)` for a bulk `SummarizedExperiment`, one sample per
#'   dataset for a MarchR project, and the file or folder name (or the
#'   column names of a multi-sample table) for a path. For a path, one value
#'   renames the sample, and for Cell Ranger output one value per barcode
#'   splits it into samples.
#' @param reported_sex optional reported sex: a metadata column name or one
#'   value per cell (combined per sample as in [predictSex()]), or one value
#'   per sample (named by sample, or in the order the samples first appear).
#'   Added as a `reported_sex` column.
#' @param use_assay the assay to read. Default `NULL`: the active assay
#'   (Seurat), `"GeneExpressionMatrix"` (MarchR) or `"counts"`. If there is no
#'   `"counts"` assay it stops and lists the assays, so normalized values are
#'   never read by mistake.
#' @param use_layer `Seurat` only: the layer to read. Default `NULL`:
#'   `"counts"`. Split layers (`counts.1`, `counts.2`, ...) are read together.
#' @param min_marker_reads_per_sample minimum counts on the marker genes (both
#'   classes together) for `evidence_ok = TRUE`. Default 20. Not applied
#'   when a whole marker class is absent.
#'
#' @return a tibble with one row per sample: `sample`, `male_signal` and
#'   `female_signal` (mean CPM over the class's marker genes in the data, 0
#'   for an absent class), `n_cells` (`NA` for bulk), `library_size` (total
#'   counts), `marker_reads` (counts on all marker genes),
#'   `n_male_genes_present`, `n_female_genes_present`,
#'   `n_total_genes_present` (marker genes with nonzero counts),
#'   `n_male_genes_measured`, `n_female_genes_measured` (marker genes in the
#'   data), `evidence_ok` and `absent_marker_class` (`NA`, `"male"` or
#'   `"female"`).
#'   The counts behind the signal, one row per sample and marker, are
#'   attached as the attribute `marker_counts` (see [predictSex()]).
#'
#' @details
#' **Bulk and single-cell input.** For a bulk matrix, use
#' `sample_labels = colnames(object)`. For cells, give one label per cell
#' (e.g. donor ID). If every sample is one column, columns are treated as
#' samples and `n_cells` is `NA`. A pseudobulk matrix can hold just the
#' marker genes plus one row with the rest of each column's counts (e.g.
#' `"other-genes"`), which keeps the CPM exact.
#'
#' **Absent marker class.** If no marker of one class is in the data (e.g.
#' no Y genes in an all-female dataset), that signal is set to 0 with a
#' warning and [predictSex()] calls sex from the other class. This is valid
#' if the genes are unexpressed or missing from the species' gene models,
#' but the calls will be wrong if a symbol or species mismatch or feature
#' filtering removed them. One gene is enough for a class to count as
#' present. If both classes are absent, it stops.
#'
#' **Zero counts.** It stops if every marker gene has zero counts in every
#' sample. It warns if one class is all zero across two or more samples,
#' which is expected in a single-sex cohort but can also mean the genes were
#' removed.
#'
#' **Files.** Cell Ranger output is one sample (gene expression features
#' only) and `.h5` needs the `hdf5r` package. A count file gives one sample
#' per count column. For STAR, the strand column with the most reads is
#' used. Salmon and kallisto transcript names must carry the gene symbol
#' (GENCODE-style, e.g. `ENST...|ENSG...|...|XIST|...`), or use Salmon's
#' `quant.genes.sf`. For BAM or CRAM files, use [extractRNABam()].
#'
#' @examples
#' data(sample_data)
#' markers <- getSexMarkers(species = "human", modality = "RNA")
#' extractRNA(sample_data, markers, sample_labels = "sample")
#'
#' @export
extractRNA <- function(object,
                       markers,
                       sample_labels = NULL,
                       reported_sex = NULL,
                       use_assay = NULL,
                       use_layer = NULL,
                       min_marker_reads_per_sample = 20) {
  .checkMinMarkerReads(min_marker_reads_per_sample)
  .getMatrix(object, markers = markers, sample_labels = sample_labels,
             use_assay = use_assay, use_layer = use_layer,
             min_marker_reads_per_sample = min_marker_reads_per_sample, reported_sex = reported_sex)
}
