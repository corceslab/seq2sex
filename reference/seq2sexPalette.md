# Color palette for seq2sex sex categories

Fixed colors for every category the seq2sex plots use: `"M"`, `"F"`,
`"ambiguous"`, `"insufficient_evidence"`, `"uncalibrated"` (same grey as
`"insufficient_evidence"`), `"mixed"` and `"mismatch"`.

## Usage

``` r
seq2sexPalette()
```

## Value

a named character vector of hex colors.

## Examples

``` r
seq2sexPalette()
#>                     M                     F             ambiguous 
#>             "#00B3EA"             "#FF4D73"             "#C9A0DC" 
#> insufficient_evidence          uncalibrated                 mixed 
#>             "#BBBBBB"             "#BBBBBB"             "#8E7CC3" 
#>              mismatch 
#>             "#FFB300" 
```
