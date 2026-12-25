# Panel borders and gutters for any faceted figure

A thin border and a wider gap between panels that are compared with each
other. Without them, two scatter plots side by side can look like one.
It is not part of
[`theme_cyto()`](https://bhagesh-h.github.io/cyRAVEN/reference/theme_cyto.md),
because figures with a single panel need no border.

## Usage

``` r
theme_panel_borders(colors = fcs_colors(), spacing = 0.7)
```

## Arguments

- colors:

  Named list of colours; defaults to the package palette. Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

- spacing:

  Gutter between panels, in lines. Default `0.7`.

## Value

a ggplot2 theme object, to be added to another theme.

## Examples

``` r
library(ggplot2)
ggplot(mtcars, aes(wt, mpg)) +
    geom_point() +
    facet_wrap(~cyl) +
    theme_cyto() +
    theme_panel_borders()
```
