# Plot the male/female signal ratio of each sample

Shows the ratio of male to female marker signal that each call rests on,
for any modality. By default a dot plot: one point per sample along the
ratio, in one row per reported sex, colored by predicted sex, with
mismatches (predicted sex different from reported sex) highlighted and
labeled. The thresholds are drawn as dashed lines and the female,
ambiguous and male zones are shaded.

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

  the list returned by
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md),
  or a tibble with `ratio` and `predicted_sex` columns (e.g.
  [`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md)
  output, or `predictSex()$results`). With the list, the thresholds are
  taken from its `parameters` unless given below. A `reported_sex`
  column splits the samples by reported sex (without it, or where it is
  missing, they are in a row labeled `"Unknown"`) and adds mismatch
  coloring; with a `sample` column too, mismatches are listed and
  labeled.

- male_threshold, female_threshold:

  the thresholds to draw. If `NULL`, taken from `results$parameters`
  when `results` is the
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  list. Otherwise the default thresholds of the modality the results
  come from (a `modality` column, or the `"modality"` attribute that
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  sets on its `results`): RNA 2 and 0.1, ATAC 0.5 and 0.1, WGS 0.5 and
  0.2; the RNA ones when the modality is not known.

- plot_type:

  `"dotplot"` (default; one point per sample) or `"histogram"` (for many
  samples). The dot plot spreads overlapping points with the
  `ggbeeswarm` package and labels mismatches with `ggrepel`, when they
  are installed.

- log_scale:

  plot `log10(ratio)` (default) or the ratio.

- bins:

  number of histogram bins (histogram only).

- title, subtitle:

  optional. The default subtitle lists the mismatches and any sample
  that cannot be plotted (e.g. a ratio of 0 on the log scale). The
  thresholds used are in `results$parameters$threshold_note`.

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
