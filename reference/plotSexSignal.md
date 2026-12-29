# Plot male- against female-associated signal

Scatter plot of female marker signal (x) against male marker signal (y),
one point per sample, for any modality. The two thresholds are drawn as
dashed lines, and the male (above the upper line), ambiguous and female
(below the lower line) zones are shaded. Points are colored as in
[`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md),
and mismatches are labeled (with the `ggrepel` package, if installed).

## Usage

``` r
plotSexSignal(
  results,
  male_threshold = NULL,
  female_threshold = NULL,
  pseudocount = NULL,
  log_scale = TRUE,
  title = NULL,
  subtitle = NULL
)
```

## Arguments

- results:

  the list returned by
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md),
  or a tibble with `male_signal`, `female_signal` and `predicted_sex`
  columns (e.g.
  [`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md)
  output, or `predictSex()$results`). With the list, the thresholds and
  pseudocount are taken from its `parameters` unless given below. A
  `reported_sex` column adds mismatch coloring; with a `sample` column
  too, the mismatches are listed and labeled.

- male_threshold, female_threshold:

  the thresholds to draw. If `NULL`, taken from `results$parameters`
  when `results` is the
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  list. Otherwise the default thresholds of the modality the results
  come from (a `modality` column, or the `"modality"` attribute that
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  sets on its `results`): RNA 2 and 0.1, ATAC 0.5 and 0.1, WGS 0.5 and
  0.2; the RNA ones when the modality is not known.

- pseudocount:

  added to both signals on the log scale, so that the axes show
  `log10(signal + pseudocount)`, match the ratio that was classified and
  keep a zero signal on the plot. If `NULL`, taken from
  `results$parameters` when available, otherwise 1.

- log_scale:

  plot `log10(signal + pseudocount)` on both axes (default) or the
  signal.

- title, subtitle:

  optional. The default subtitle lists the mismatches and any sample
  that cannot be plotted (e.g. a zero signal on the log scale with
  `pseudocount = 0`). The thresholds used are in
  `results$parameters$threshold_note`.

## Value

a `ggplot2` object.

## Examples

``` r
data(sample_data)
res <- predictSex(sample_data, modality = "RNA", species = "human",
                  sample_labels = "sample", reported_sex = "reported_sex",
                  verbose = FALSE)
if (requireNamespace("ggplot2", quietly = TRUE)) plotSexSignal(res)

```
