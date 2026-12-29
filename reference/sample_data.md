# Example RNA data

A small Seurat object from human dorsal striatum single-nucleus RNA-seq
(Phan et al. 2024, Nat Commun,
[doi:10.1038/s41467-024-45165-7](https://doi.org/10.1038/s41467-024-45165-7)
; CELLxGENE, CC BY 4.0), used in the tutorial: 50 randomly chosen nuclei
from each of 12 donors (6 female, 6 male).

## Usage

``` r
sample_data
```

## Format

A Seurat object with 11 features (the 10 human RNA marker genes and
`other-genes`) and 600 cells (12 samples of 50 cells):

- counts:

  raw counts (assay `"RNA"`, layer `"counts"`)

- meta.data:

  includes columns `sample` (`"S1"` to `"S12"`, one per donor) and
  `reported_sex` (`"Male"` or `"Female"`)

## Details

To keep the object small, only the marker genes are kept as features,
plus one feature, `other-genes`, that holds the sum of every other
gene's counts in each cell. Each cell's total counts, and so the CPM
values, are therefore the same as in the full data. The script that made
it is in the package source, in `data-raw/`.

## Examples

``` r
data(sample_data)
if (requireNamespace("SeuratObject", quietly = TRUE)) {
  table(sample_data$sample, sample_data$reported_sex)
}
#>      
#>       Female Male
#>   S1      50    0
#>   S10     50    0
#>   S11      0   50
#>   S12      0   50
#>   S2       0   50
#>   S3       0   50
#>   S4      50    0
#>   S5      50    0
#>   S6      50    0
#>   S7       0   50
#>   S8      50    0
#>   S9       0   50
```
