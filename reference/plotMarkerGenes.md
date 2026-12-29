# Plot the CPM of each marker gene per sample (RNA)

Plots the CPM of every marker gene in every sample, one panel per gene,
to show which genes drove a call. Points are split by reported sex,
colored by predicted sex, and mismatches are highlighted and labeled.
With the `ggh4x` package installed, panel headers are colored by marker
class. Marker genes missing from the data are named in the caption.

## Usage

``` r
plotMarkerGenes(
  object,
  markers = NULL,
  results = NULL,
  species = NULL,
  sample_labels = NULL,
  use_assay = NULL,
  use_layer = NULL,
  reported_sex = NULL,
  predicted_sex = NULL,
  plot_type = c("dotplot", "histogram"),
  log_scale = TRUE,
  bins = 30,
  title = NULL,
  subtitle = NULL,
  verbose = TRUE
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

  a markers tibble from `getSexMarkers(assay = "RNA", ...)`. Default
  `NULL`: the shipped RNA markers for `species`.

- results:

  optional: the
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  list for the same `object` and `sample_labels`. Predicted and reported
  sex are taken from it (matched by sample name), and so is the species
  if `markers` and `species` are not given.

- species:

  the species whose shipped markers to use when `markers` is `NULL`.
  Default `NULL`: the species of `results`, otherwise `"human"`.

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

- reported_sex, predicted_sex:

  optional, and override `results`: one value per sample, named by
  sample (unnamed: in sorted sample-name order). `reported_sex` can also
  be a metadata column name or one value per cell, reduced to one per
  sample and read as in
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

- plot_type:

  `"dotplot"` (default; one point per sample, with samples of unknown
  reported sex under `"Unknown"`) or `"histogram"` (for many samples).
  The dot plot uses `ggbeeswarm` and `ggrepel` when installed.

- log_scale:

  plot `log10(CPM + 1)` (default) or CPM.

- bins:

  number of histogram bins.

- title, subtitle:

  optional. The default subtitle lists the mismatches.

- verbose:

  print progress messages. Default `TRUE`.

## Value

a `ggplot2` object.

## Examples

``` r
data(sample_data)
res <- predictSex(sample_data, modality = "RNA", species = "human",
                  sample_labels = "sample", reported_sex = "reported_sex",
                  verbose = FALSE)
if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("tidyr", quietly = TRUE)) {
  plotMarkerGenes(sample_data, results = res, sample_labels = "sample", verbose = FALSE)
}

```
