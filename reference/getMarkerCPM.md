# Get the CPM of each marker gene per sample (RNA)

Pseudobulks `object` by sample and returns the CPM of each marker gene
present: the per-gene values that
[`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md)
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

  raw counts, as one of:

  - a `Seurat`, `SingleCellExperiment` or `SummarizedExperiment` object
    (including a `DESeqDataSet`), in memory or on disk (BPCells);

  - a MarchR project (genes matched by symbol);

  - a gene x cell/sample matrix (`matrix`, `dgCMatrix` or BPCells
    `IterableMatrix`);

  - a path to Cell Ranger output (matrix folder, `outs` folder or
    `.h5`), a count file from STAR, featureCounts, HTSeq, RSEM, Salmon
    or kallisto, or a gene x sample count table (e.g. nf-core/rnaseq
    `salmon.merged.gene_counts.tsv`).

- markers:

  a markers tibble from `getSexMarkers(modality = "RNA", ...)`.

- sample_labels:

  which sample each column belongs to: a metadata column name, or a
  vector of length `ncol(object)`. Columns labeled `NA` are dropped,
  with a message. Required for cell-level data. Defaults:
  `colnames(object)` for a bulk `SummarizedExperiment`, one sample per
  dataset for a MarchR project, and the file or folder name (or the
  column names of a multi-sample table) for a path. For a path, one
  value renames the sample, and for Cell Ranger output one value per
  barcode splits it into samples.

- use_assay:

  the assay to read. Default `NULL`: the active assay (Seurat),
  `"GeneExpressionMatrix"` (MarchR) or `"counts"`. If there is no
  `"counts"` assay it stops and lists the assays, so normalized values
  are never read by mistake.

- use_layer:

  `Seurat` only: the layer to read. Default `NULL`: `"counts"`. Split
  layers (`counts.1`, `counts.2`, ...) are read together.

## Value

a long-format tibble with columns `gene`, `class`, `sample`, `cpm`.

## Examples

``` r
data(sample_data)
markers <- getSexMarkers(species = "human", modality = "RNA")
head(getMarkerCPM(sample_data, markers, sample_labels = "sample"))
#> # A tibble: 6 × 4
#>   gene  class  sample   cpm
#>   <chr> <chr>  <chr>  <dbl>
#> 1 XIST  female S1     1218.
#> 2 XIST  female S2        0 
#> 3 XIST  female S3        0 
#> 4 XIST  female S4      880.
#> 5 XIST  female S5     1083.
#> 6 XIST  female S6     1244.
```
