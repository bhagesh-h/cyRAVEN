# Cohort composition heatmap ("confusion matrix")

For each population, the share of its cells that comes from each cohort,
after scaling every cohort to the same number of cells. Without the
scaling the cohort with the most cells would dominate every population.
With it, a row that is not close to uniform shows a population that
differs between cohorts.

## Usage

``` r
fig_cohort_confusion(
  cells,
  outfile,
  group_col = "cohort",
  pop_col = "population_label",
  norm_to = 1000,
  panel_label = "",
  dpi = 300,
  colors = fcs_colors()
)
```

## Arguments

- cells:

  Embedded cell table: one row per cell, carrying `umap_1`/`umap_2`,
  `sample_id`, `population_label` and one column per marker.

- outfile:

  Path to write the figure to.

- group_col:

  Name of the column holding the biological grouping (cohort). Default
  `"cohort"`.

- pop_col:

  Name of the column holding the population label. Default
  `"population_label"`.

- norm_to:

  Notional cell count each group is normalised to before shares are
  taken. Default `1000`.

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

invisibly, the data.frame behind the tiles (one row per population and
cohort), or `NULL` when there was nothing to draw. The figure is written
to `outfile`.

## Details

The cells of all donors in a cohort are combined, so this figure is not
a test. The test per sample is shown in group_comparison.png.

## Examples

``` r
set.seed(1)
x <- example_cohort()
out <- tempfile(fileext = ".png")
fig_cohort_confusion(x$cells, out, dpi = 100)
#> [12:19:12] [fig] wrote /tmp/RtmpBfYHbu/file1b1d1fec77a0.png (5 populations x 2 cohorts)
file.exists(out)
#> [1] TRUE
```
