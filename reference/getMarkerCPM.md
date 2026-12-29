# Get the CPM of each marker gene per sample (RNA)

Pseudobulks `object` by sample and returns the CPM of each marker gene
that is present: the per-gene values that
[`extractRNA()`](https://corceslab.github.io/seq2sex/reference/extractRNA.md)
averages into `male_signal` and `female_signal`.

## Usage

``` r
getMarkerCPM(
  object,
  markers,
  sample_labels = NULL,
  use_assay = NULL,
  use_layer = NULL
)
```

## Arguments

- object:

  any RNA input that
  [`extractRNA()`](https://corceslab.github.io/seq2sex/reference/extractRNA.md)
  accepts: a `Seurat`, `SingleCellExperiment` or `SummarizedExperiment`
  object, a MarchR project, a plain feature (gene) x cell/sample matrix
  of raw counts, or the path to a count file or Cell Ranger output.

- markers:

  a markers tibble from `getSexMarkers(assay = "RNA", ...)`.

- sample_labels:

  which sample each column belongs to, as for
  [`extractRNA()`](https://corceslab.github.io/seq2sex/reference/extractRNA.md):
  a metadata column name, or a vector of length `ncol(object)`. Required
  for cell-level data; bulk `SummarizedExperiment` objects and count
  files default to one sample per column or file.

- use_assay:

  for `Seurat`/`SingleCellExperiment`/`SummarizedExperiment`: the assay
  to read counts from. Default `NULL` uses the active assay (Seurat) or
  the `"counts"` assay (it stops if there is none, listing the assays,
  so that normalized values are never read by mistake).

- use_layer:

  for `Seurat` only: the layer (formerly "slot") to read counts from.
  Default `NULL` uses `"counts"`. Counts split over several layers
  (`counts.1`, `counts.2`, ..., e.g. after
  [`split()`](https://rdrr.io/r/base/split.html)) are read together.

## Value

a long-format tibble with columns `gene`, `class`, `sample`, `cpm`.

## Examples

``` r
data(sample_data)
markers <- getSexMarkers(species = "human", assay = "RNA")
head(getMarkerCPM(sample_data, markers, sample_labels = "sample"))
#> # A tibble: 6 × 4
#>   gene  class  sample   cpm
#>   <chr> <chr>  <chr>  <dbl>
#> 1 XIST  female S1     1218.
#> 2 XIST  female S10    1136.
#> 3 XIST  female S11       0 
#> 4 XIST  female S12       0 
#> 5 XIST  female S2        0 
#> 6 XIST  female S3        0 
```
