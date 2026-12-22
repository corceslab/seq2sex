#' Example RNA data
#'
#' A small Seurat object from human dorsal striatum single-nucleus RNA-seq
#' (Phan et al. 2024, Nat Commun, \doi{10.1038/s41467-024-45165-7};
#' CELLxGENE, CC BY 4.0), used in the tutorial: 50 randomly chosen nuclei
#' from each of 12 donors (6 female, 6 male).
#'
#' To keep the object small, only the marker genes are kept as features,
#' plus one feature, `other-genes`, that holds the sum of every other gene's
#' counts in each cell. Each cell's total counts, and so the CPM values, are
#' therefore the same as in the full data. The script that made it is in the
#' package source, in `data-raw/`.
#'
#' @format A Seurat object with 11 features (the 10 human RNA marker genes
#'   and `other-genes`) and 600 cells (12 replicates of 50 cells):
#' \describe{
#'   \item{counts}{raw counts (assay `"RNA"`, layer `"counts"`)}
#'   \item{meta.data}{includes columns `replicate` (`"S1"` to `"S12"`, one
#'   per donor) and `reported_sex` (`"Male"` or `"Female"`)}
#' }
#'
#' @examples
#' data(sample_data)
#' if (requireNamespace("SeuratObject", quietly = TRUE)) {
#'   table(sample_data$replicate, sample_data$reported_sex)
#' }
"sample_data"
