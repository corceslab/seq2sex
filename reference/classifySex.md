# Classify sex from male- and female-associated signal

The classification step shared by every modality. Computes
`ratio = (male_signal + pseudocount) / (female_signal + pseudocount)`
and calls each value `"M"` if `ratio > male_threshold`, `"F"` if
`ratio <= female_threshold`, and `"ambiguous"` in between. Unlike
[`predictSex()`](https://corceslab.github.io/seq2sex/reference/predictSex.md),
it uses the thresholds as given and does no calibration.

## Usage

``` r
classifySex(
  male_signal,
  female_signal,
  pseudocount = 1,
  male_threshold = 2,
  female_threshold = 0.1,
  evidence_ok = TRUE
)
```

## Arguments

- male_signal:

  numeric vector of male-associated signal.

- female_signal:

  numeric vector of female-associated signal, the same length as
  `male_signal`.

- pseudocount:

  added to both signals before taking the ratio. Default 1.

- male_threshold, female_threshold:

  numeric thresholds on `ratio`; `female_threshold` must be less than
  `male_threshold`. Defaults 2 and 0.1 (the RNA defaults).

- evidence_ok:

  logical, recycled to the length of `male_signal`. Values that are
  `FALSE` or `NA` are labeled `"insufficient_evidence"`. Mainly used by
  [`predictSex()`](https://corceslab.github.io/seq2sex/reference/predictSex.md).
  Default `TRUE`.

## Value

a tibble with columns `male_signal`, `female_signal`, `ratio`,
`predicted_sex` (`"M"`, `"F"`, `"ambiguous"` or
`"insufficient_evidence"`; also `"insufficient_evidence"` when `ratio`
is `NA`) and `evidence_ok`.

## Examples

``` r
classifySex(male_signal = c(500, 2, 0), female_signal = c(10, 800, 5))
#> # A tibble: 3 × 5
#>   male_signal female_signal    ratio predicted_sex evidence_ok
#>         <dbl>         <dbl>    <dbl> <chr>         <lgl>      
#> 1         500            10 45.5     M             TRUE       
#> 2           2           800  0.00375 F             TRUE       
#> 3           0             5  0.167   ambiguous     TRUE       
```
