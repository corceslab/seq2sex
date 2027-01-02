# Plot male- against female-associated signal

Scatter plot of female (x) against male (y) marker signal, one point per
sample, for any modality. Thresholds are dashed lines, and the zones are
shaded as in
[`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md).
Mismatches are labeled (with `ggrepel`, if installed).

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

  the
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  list, or a tibble with `male_signal`, `female_signal` and
  `predicted_sex` columns (e.g. from
  [`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md)).
  A `reported_sex` column adds mismatch coloring. With a `sample` column
  too, mismatches are listed and labeled.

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

- pseudocount:

  added to both signals on the log scale, so the axes match the
  classified ratio and zero signals stay on the plot. Default `NULL`:
  from `results$parameters`, or the one stored with a results table from
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md);
  otherwise 1 (0 for WGS).

- log_scale:

  plot `log10(signal + pseudocount)` (default) or the signal.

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
if (requireNamespace("ggplot2", quietly = TRUE)) plotSexSignal(res)

```
