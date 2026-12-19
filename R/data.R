#' Example RNA data
#'
#' A small Seurat object downsampled from human renal cortex
#' single-nucleus/single-cell RNA-seq (Acera-Mateos et al. 2025, bioRxiv),
#' used in the tutorial.
#'
#' @format A Seurat object with 9 features (the human RNA marker genes
#'   except EIF1AY) and 1300 cells (13 replicates of 100 cells):
#' \describe{
#'   \item{counts}{raw counts (assay `"RNA"`, layer `"counts"`)}
#'   \item{meta.data}{columns `replicate` (`"S1"` to `"S13"`) and
#'   `reported_sex` (`"Male"` or `"Female"`)}
#' }
"sample_data"
