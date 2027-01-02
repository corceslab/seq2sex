# Plot the marker signal behind each call

Plots every marker in every sample, one panel per marker, to show which
markers drove a call. Points are split by reported sex, colored by
predicted sex, and mismatches are labeled. With the `ggh4x` package
installed, panel headers are colored by marker class.

## Usage

``` r
plotMarkers(
  results = NULL,
  object = NULL,
  markers = NULL,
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

- results:

  the list returned by
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).
  An RNA object given here instead is read as `object`.

- object:

  optional: an RNA object or count matrix (see
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md))
  to compute marker CPM from.

- markers:

  with `object`: a markers tibble from
  `getSexMarkers(modality = "RNA", ...)`. Default `NULL`: the shipped
  RNA markers for `species`.

- species:

  with `object` and no `markers`: the species whose shipped markers to
  use. Default `NULL`: the species of `results`, otherwise `"human"`.

- sample_labels, use_assay, use_layer:

  with `object`: as in
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

- reported_sex, predicted_sex:

  optional, and override `results`: one value per sample, named by
  sample (unnamed: in the order the samples first appear). With
  `object`, `reported_sex` can also be a metadata column name or one
  value per cell, read as in
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

- plot_type:

  `"dotplot"` (default; one point per sample, split by reported sex,
  with samples of unknown reported sex under `"Unknown"`) or
  `"histogram"` (for many samples). The dot plot uses `ggbeeswarm` and
  `ggrepel` when installed.

- log_scale:

  plot `log10(value + 1)` (default) or the value.

- bins:

  number of histogram bins.

- title, subtitle:

  optional. The default subtitle lists the mismatches.

- verbose:

  print progress messages. Default `TRUE`.

## Value

a `ggplot2` object.

## Details

Give either:

- `results`, the list returned by
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md),
  for any modality. Its `marker_counts` are plotted, each scaled to the
  sample's depth: RNA counts per million reads (CPM); ATAC fragments per
  million fragments on the reference chromosome (human chr21, mouse
  chr19; samples without that count are left out with a warning, and raw
  fragment counts are shown when no sample has it, as with your own
  markers or files without that chromosome); WGS reads per Mb of the
  chromosome.

- `object`, an RNA object or count matrix as given to
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md),
  with the same `sample_labels`. Marker CPM are computed from it, so
  `markers` can be other genes than those used for the calls. Give
  `results` as well to color the samples by predicted sex.

RNA marker genes missing from the data are named in the caption.

## Examples

``` r
data(sample_data)
res <- predictSex(sample_data, modality = "RNA", species = "human",
                  sample_labels = "sample", reported_sex = "reported_sex",
                  verbose = FALSE)
if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("tidyr", quietly = TRUE)) {
  plotMarkers(res)
  plotMarkers(res, object = sample_data, sample_labels = "sample", verbose = FALSE)
}

```
