# Minimal theme of the figures

Minimal theme of the figures

## Usage

``` r
theme_cyto(base_size = 11, colors = fcs_colors())
```

## Arguments

- base_size:

  Base font size in points. Default `11`.

- colors:

  Named list of colours; defaults to the package palette. See
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).
  Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

## Value

a ggplot2 theme object.

## Examples

``` r
library(ggplot2)
ggplot(mtcars, aes(wt, mpg)) + geom_point() + theme_cyto()
```
