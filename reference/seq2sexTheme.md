# seq2sex ggplot theme

The ggplot2 theme used by the seq2sex plotting functions, adapted from
`permuteDEtheme()` in the permuteDE package.

## Usage

``` r
seq2sexTheme(
  color = "black",
  base_size = 10,
  base_line_linewidth = 0.5,
  base_rect_linewidth = 0.5,
  axis_title_size = 12,
  plot_title_size = 14,
  plot_margin_cm = 1,
  legend_text_size = 10,
  legend_position = "bottom",
  legend_title_hjust = 0,
  legend_title_vjust = 0.5,
  axis_tick_length_mm = 1,
  rotate_x_axis_text_90 = FALSE,
  rotate_y_axis_text_90 = FALSE
)
```

## Arguments

- color:

  Color of text and lines.

- base_size:

  Base font size.

- base_line_linewidth, base_rect_linewidth:

  Base line/border widths.

- axis_title_size, plot_title_size:

  Font sizes for axis/plot titles.

- plot_margin_cm:

  Plot margin, in cm.

- legend_text_size:

  Legend font size.

- legend_position:

  Legend placement.

- legend_title_hjust, legend_title_vjust:

  Legend title justification.

- axis_tick_length_mm:

  Axis tick length, in mm.

- rotate_x_axis_text_90, rotate_y_axis_text_90:

  Rotate axis text 90 degrees.

## Value

a `ggplot2` theme.

## Examples

``` r
if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
    ggplot2::geom_point() +
    seq2sexTheme()
}

```
