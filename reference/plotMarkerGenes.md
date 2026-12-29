# Plot the CPM of each marker gene per sample (RNA)

Shows the CPM of every marker gene in every sample, one panel per gene,
to show which genes drove a call. By default a dot plot: one point per
sample, split by reported sex and colored by predicted sex, with
mismatches (predicted sex different from reported sex) highlighted and
labeled. With the `ggh4x` package installed, each gene's panel header is
colored by its class (female or male marker).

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

  any RNA input that
  [`extractRNA()`](https://corceslab.github.io/seq2sex/reference/extractRNA.md)
  accepts: a `Seurat`, `SingleCellExperiment` or `SummarizedExperiment`
  object, a MarchR project, a plain feature (gene) x cell/sample matrix
  of raw counts, or the path to a count file or Cell Ranger output.

- markers:

  a markers tibble from `getSexMarkers(assay = "RNA", ...)`. If `NULL`
  (default), the shipped RNA markers for `species` are used; give
  `markers` for a custom marker set.

- results:

  optional: the list returned by
  [`predictSex()`](https://corceslab.github.io/seq2sex/reference/predictSex.md)
  for the same `object` and `sample_labels`. The predicted and reported
  sex of each sample are taken from it (matched by sample name), and so
  is the species when `markers` and `species` are not given.

- species:

  used only when `markers` is `NULL`: the species whose shipped RNA
  markers to use (see
  [`predictSex()`](https://corceslab.github.io/seq2sex/reference/predictSex.md)).
  Default `NULL`: the species of `results`, otherwise `"human"`.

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

- reported_sex, predicted_sex:

  optional, instead of `results`: one value per sample, as a vector
  named by sample (or, unnamed, one value per sample in the sorted order
  of the sample names). `reported_sex` can also be a metadata column
  name or a vector with one value per cell, reduced to one value per
  sample as in
  [`predictSex()`](https://corceslab.github.io/seq2sex/reference/predictSex.md);
  it is read by its first letter, ignoring case. Values given here
  replace those from `results`.

- plot_type:

  `"dotplot"` (default; one point per sample, split by reported sex,
  with samples without one under `"Unknown"`) or `"histogram"` (a
  histogram for each gene instead of points; for many samples). The dot
  plot spreads overlapping points with the `ggbeeswarm` package and
  labels mismatches with `ggrepel`, when they are installed. Marker
  genes missing from the data are named in the caption.

- log_scale:

  plot `log10(CPM + 1)` (default) or CPM.

- bins:

  number of histogram bins (histogram only).

- title, subtitle:

  optional. The default subtitle lists the mismatches.

- verbose:

  logical; print progress messages. Default `TRUE`.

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
