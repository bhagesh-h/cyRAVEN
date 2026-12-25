# FlowJo-style Multigraph Overlay: every cluster x every marker, one peak per group

One row per cluster, one column per marker, and one density curve per
study group, like the "Make Multigraph Overlay" histograms of the FlowJo
Layout Editor
(docs.flowjo.com/flowjo/graphical-reports/graph-options-and-
annotation/le-mgo/). A panel shows whether a marker has the same
intensity in every group within one cluster, which figures of abundance
cannot show.

## Usage

``` r
fig_multigraph_overlay(
  cells,
  outfile,
  markers,
  group_col = "cohort",
  min_cells = 20L,
  panel_label = "",
  dpi = 200,
  subcluster = NULL,
  reference = NULL,
  colors = fcs_colors(),
  scale_label = "asinh intensity"
)
```

## Arguments

- cells:

  embedding cell table (population_label, group_col, marker cols)

- outfile:

  Path to write the figure to.

- markers:

  marker columns to draw, normally the UMAP feature set

- group_col:

  Name of the column holding the biological grouping (cohort). Default
  `"cohort"`.

- min_cells:

  a group needs at least this many cells in a population before its
  curve is drawn; below it a KDE is noise shaped like a result.

- panel_label:

  Marker-panel name added to the figure title; empty for none. Default
  `""`.

- dpi:

  Resolution in dots per inch. May be reduced automatically to respect
  the raster ceiling; see
  [`safe_ggsave()`](https://bhagesh-h.github.io/cyRAVEN/reference/safe_ggsave.md).
  Default `200`.

- subcluster:

  Integer vector of subcluster assignments, one per cell.

- reference:

  The group every other group is compared against.

- colors:

  Named list of colours; defaults to the package palette. See
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).
  Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

- scale_label:

  Name of the scale the intensities are on, the run's `transform$label`
  ("asinh intensity", "logicle intensity"). Default `"asinh intensity"`.

## Value

invisibly, a list with the two parts of the figure as ggplot objects,
`umap` and `peaks`, or `NULL` when there was nothing to draw. The figure
is written to `outfile`.

## Details

Each curve is scaled to a maximum of 100, so the shapes and positions
can be compared between groups of different size. Abundance is shown in
population_frequencies.png and group_comparison.png.

The curves are computed with stats::density() before plotting, for the
reason given in fig_gating_qc().

## Examples

``` r
set.seed(1)
x <- example_cohort()
out <- tempfile(fileext = ".png")
fig_multigraph_overlay(
    x$cells,
    out,
    markers = c("CD3", "CD8", "CD38"),
    dpi = 100
)
#> [12:19:54] [fig] wrote /tmp/RtmpBfYHbu/file1b1d4a7d1edc.png (5 cluster-subcluster compartment(s) x 3 marker(s) x 2 study/studies; UMAP panels: pooled + 2; 100 dpi)
file.exists(out)
#> [1] TRUE
```
