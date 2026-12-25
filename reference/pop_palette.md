# Discrete palette that stays distinguishable for many populations

The colours are ordered so that the first n are well separated for every
n. They were compared in CIE Lab space at an opacity of 0.35 over white,
as points are drawn in a large UMAP: every pair is at least 9.2 units
apart, and every colour at least 16.4 from the grey of the remaining
cells. The first six are warm and the next three are bright cool
colours. From the tenth population on, colours come from hcl.colors().

## Usage

``` r
pop_palette(n, colors = fcs_colors())
```

## Arguments

- n:

  Number of items.

- colors:

  Named list of colours; defaults to the package palette. See
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).
  Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

## Value

a character vector of `n` colours.
