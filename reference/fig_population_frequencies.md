# Population frequencies, one panel per population

Drawn with fig_group_comparison(), so it has the same layout as the
comparison of the groups. Each panel has its own y-axis, so rare
populations can be read as well as frequent ones.

## Usage

``` r
fig_population_frequencies(
  freq,
  outfile,
  panel_label = "",
  dpi = 300,
  colors = fcs_colors()
)
```

## Arguments

- freq:

  population_frequencies table; rows flagged `is_control` are DROPPED,
  because a control's percentages are fractions of a quantile- fallback
  slice rather than of a real CD45+ population, plotting them beside
  stained samples invites a false comparison. split by group with tests;
  when absent all samples form one group and the panels show the pooled
  mean/median/SD/points.

- outfile:

  Path to write the figure to.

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

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.

## Examples

``` r
set.seed(1)
x <- example_cohort()
out <- tempfile(fileext = ".png")
fig_population_frequencies(x$freq, out, dpi = 100)
#> [12:19:57] [fig] wrote /tmp/RtmpBfYHbu/file1b1d22bea161.png (4 populations, 1 groups, y = pct_of_cd45_pos)
file.exists(out)
#> [1] TRUE
```
