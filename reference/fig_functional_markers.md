# Functional-marker positivity figure

Draws functional_markers.csv with fig_group_comparison(), with the same
bars, points and Wilcoxon brackets as the abundance of the populations.

## Usage

``` r
fig_functional_markers(
  fx,
  outfile,
  group_of = NULL,
  stats = NULL,
  reference = NULL,
  p_source = c("raw", "BH"),
  ncol = 3L,
  panel_label = "",
  dpi = 300,
  colors = fcs_colors(),
  group_noun = "group"
)
```

## Arguments

- fx:

  functional_markers table (sample_id, block, population, marker,
  pct_positive, is_control). Population x marker becomes the panel key,
  because a positivity threshold only means something inside the
  population it was derived for.

- outfile:

  Path to write the figure to.

- group_of:

  optional sample_id -\> group map; NULL pools every sample into "All
  samples" (mirrors fig_population_frequencies()).

- stats:

  Statistics table from the matching stats\_ function, used to annotate
  the figure.

- reference:

  The group every other group is compared against.

- p_source:

  Which p-value the figure annotates: raw or BH-adjusted. Default
  `c("raw", "BH")`.

- ncol:

  Number of panel columns; NULL computes one that keeps the canvas
  roughly square. Default `3L`.

- panel_label:

  Marker-panel name added to the figure title; empty for none. Default
  `""`.

- dpi:

  Resolution in dots per inch. May be reduced automatically to respect
  the raster ceiling; see
  [`safe_ggsave()`](https://bhagesh-h.github.io/cyRAVEN/reference/safe_ggsave.md).
  Default `300`.

- colors:

  Named list of colours; defaults to the package palette. See
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).
  Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

- group_noun:

  what the groups are, completing the title; see
  [`fig_group_comparison()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_group_comparison.md).

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.

## Examples

``` r
set.seed(1)
x <- example_cohort()
cd38 <- x$mfi[x$mfi$marker == "CD38", ]
out <- tempfile(fileext = ".png")
fig_functional_markers(
    cd38,
    out,
    group_of = x$group_of,
    reference = "control",
    dpi = 100
)
#> [12:19:29] [fig] wrote /tmp/RtmpBfYHbu/file1b1dfd0226a.png (4 populations, 2 groups, y = pct_positive)
file.exists(out)
#> [1] TRUE
```
