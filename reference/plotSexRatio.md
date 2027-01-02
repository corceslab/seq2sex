# Plot the male/female signal ratio of each sample

Plots the male/female signal ratio that each call rests on, for any
modality. In the default dot plot, samples are in one row per reported
sex, colored by predicted sex, with mismatches highlighted and labeled.
Thresholds are dashed lines, and the female, ambiguous and male zones
are shaded.

## Usage

``` r
plotSexRatio(
  results,
  male_threshold = NULL,
  female_threshold = NULL,
  plot_type = c("dotplot", "histogram"),
  log_scale = TRUE,
  bins = 50,
  title = NULL,
  subtitle = NULL
)
```

## Arguments

- results:

  the
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  list, or a tibble with `ratio` and `predicted_sex` columns (e.g. from
  [`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md)).
  A `reported_sex` column splits the rows by reported sex (`"Unknown"`
  if missing) and adds mismatch coloring. With a `sample` column too,
  mismatches are listed and labeled.

- male_threshold, female_threshold:

  the thresholds to draw. Default `NULL`: from `results$parameters` for
  the
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  list, or those stored with a results table from
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  (a table combined from several calls keeps those of the first, so give
  them here); otherwise the modality defaults (RNA 2 and 0.1, ATAC 0.5
  and 0.1, WGS 0.5 and 0.2). The modality comes from a `modality` column
  or attribute, and is taken as RNA if unknown.

- plot_type:

  `"dotplot"` (default) or `"histogram"` (for many samples). The dot
  plot uses `ggbeeswarm` and `ggrepel` when installed.

- log_scale:

  plot `log10(ratio)` (default) or the ratio.

- bins:

  number of histogram bins.

- title, subtitle:

  optional. The default subtitle lists the mismatches and any sample
  that cannot be plotted on the log scale. How the thresholds were set
  is in `results$parameters$threshold_note`.

## Value

a `ggplot2` object.

## Examples

``` r
data(sample_data)
res <- predictSex(sample_data, modality = "RNA", species = "human",
                  sample_labels = "sample", reported_sex = "reported_sex",
                  verbose = FALSE)
if (requireNamespace("ggplot2", quietly = TRUE)) plotSexRatio(res)

```
