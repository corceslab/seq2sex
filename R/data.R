#' Example RNA data
#'
#' A small Seurat object downsampled from human renal cortex
#' single-nucleus/single-cell RNA-seq (Acera-Mateos et al. 2025, bioRxiv),
#' used in the tutorial.
#'
#' Only the marker genes are kept, so each cell's library size is the sum of
#' its marker gene counts. CPM values are therefore much higher than they
#' would be with every gene, and thresholds set from them are on another
#' scale.
#'
#' @format A Seurat object with 9 features (the human RNA marker genes
#'   except EIF1AY) and 1300 cells (13 replicates of 100 cells):
#' \describe{
#'   \item{counts}{raw counts (assay `"RNA"`, layer `"counts"`)}
#'   \item{meta.data}{columns `replicate` (`"S1"` to `"S13"`) and
#'   `reported_sex` (`"Male"` or `"Female"`)}
#' }
#'
#' @examples
#' data(sample_data)
#' if (requireNamespace("SeuratObject", quietly = TRUE)) {
#'   table(sample_data$replicate, sample_data$reported_sex)
#' }
"sample_data"
