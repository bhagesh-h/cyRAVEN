# Grouped abundance figure: one panel per population, bar + SD + every sample

The mean as a bar, the SD as whiskers, one point per sample, and
brackets with the tests of each group against the reference group. The
panels are lettered. In small groups the points show whether a
difference rests on one outlier.

## Usage

``` r
fig_group_comparison(
  freq,
  outfile,
  group_of,
  stats = NULL,
  reference = NULL,
  p_source = c("raw", "BH"),
  measure = "auto",
  ncol = 3L,
  panel_label = "",
  dpi = 300,
  value_col = NULL,
  value_label = NULL,
  value_caveat = NULL,
  title_noun = "Population abundance",
  group_noun = "group",
  panel_order = c("abundance", "name"),
  colors = fcs_colors()
)
```

## Arguments

- freq:

  population_frequencies table

- outfile:

  Path to write the figure to.

- group_of:

  named vector sample_id -\> group

- stats:

  output of stats_group_comparison(); NULL to skip brackets

- reference:

  The group every other group is compared against.

- p_source:

  "raw" or "BH", which p-value the brackets display

- measure:

  Which abundance measure to use. Default `"auto"`.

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

- value_col, value_label, value_caveat:

  override the abundance measure with an arbitrary numeric column of
  `freq` (must still be one row per sample_id x population). Used to
  draw the same bar/median/whisker/points layout, with the same
  Wilcoxon-bracket machinery, for tables that share `freq`'s shape but
  not its meaning, functional-marker positivity, or a derived population
  ratio.

- title_noun:

  the figure title's subject, e.g. "Population abundance" or "Functional
  marker positivity"; " by group" is appended automatically when 2+
  groups are plotted.

- group_noun:

  what the x-axis groups are, completing the title as "\<title_noun\> by
  \<group_noun\>". `"group"` by default.

- panel_order:

  `"abundance"` orders panels common to rare; `"name"` groups them by
  the part of the panel name before the first comma, the cell type, for
  callers that name panels `"<population>, <marker>"`, and orders by
  abundance within each group. Default `"abundance"`.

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
s <- stats_group_comparison(x$freq, x$group_of, reference = "control")
out <- tempfile(fileext = ".png")
fig_group_comparison(
    x$freq,
    out,
    x$group_of,
    stats = s,
    reference = "control",
    dpi = 100
)
#> [12:19:39] [fig] wrote /tmp/RtmpBfYHbu/file1b1d6979791c.png (4 populations, 2 groups, y = pct_of_cd45_pos)
file.exists(out)
#> [1] TRUE
```
