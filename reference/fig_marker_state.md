# Marker expression per population and group

Drawn with fig_group_comparison(): one panel per pair of population and
marker, with the mean as a bar, the median as a line, the SD as
whiskers, one point per sample and brackets for the Wilcoxon tests.

## Usage

``` r
fig_marker_state(
  mfi,
  outfile,
  group_of = NULL,
  stats = NULL,
  reference = NULL,
  p_source = c("raw", "BH"),
  min_cells = 20L,
  ncol = NULL,
  panel_label = "",
  max_panels = 400L,
  dpi = 300,
  colors = fcs_colors(),
  scale_label = "asinh intensity"
)
```

## Arguments

- mfi:

  Per-sample x population x marker summary table.

- outfile:

  Path to write the figure to.

- group_of:

  Named character vector mapping sample_id to group label.

- stats:

  Statistics table from the matching stats\_ function, used to annotate
  the figure.

- reference:

  The group every other group is compared against.

- p_source:

  Which p-value the figure annotates: raw or BH-adjusted. Default
  `c("raw", "BH")`.

- min_cells:

  Minimum cells a sample must contribute before it is used. Default
  `20L`.

- ncol:

  Number of panel columns; NULL computes one that keeps the canvas
  roughly square.

- panel_label:

  Marker-panel name added to the figure title; empty for none. Default
  `""`.

- max_panels:

  Ceiling on the population x marker panel count. Populations over it
  are dropped rarest-first, on abundance alone, before any test is
  consulted, and whole populations rather than individual pairs, and
  named in the log. Without a bound this figure grows as the product of
  two independently growing numbers and can exceed what the renderer can
  build. Default `400L`.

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

- scale_label:

  Name of the scale the intensities are on, the run's `transform$label`
  ("asinh intensity", "logicle intensity"). Default `"asinh intensity"`.

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.

## Details

The figure shows `pct_positive`. The axis of fig_group_comparison()
starts at zero, and transformed medians can be negative. The results for
`median_asinh` are in the CSV and in fig_population_marker_heatmap().

## Examples

``` r
set.seed(1)
x <- example_cohort()
s <- stats_marker_state(x$mfi, x$group_of, reference = "control")
out <- tempfile(fileext = ".png")
fig_marker_state(
    x$mfi[x$mfi$marker == "CD38", ],
    out,
    group_of = x$group_of,
    stats = s,
    reference = "control",
    dpi = 100
)
#> [12:19:48] [fig] wrote /tmp/RtmpBfYHbu/file1b1d4a78a545.png (4 populations, 2 groups, y = pct_positive)
file.exists(out)
#> [1] TRUE
```
