# Population + sample + covariate colouring panel set

The main UMAP figure of one panel group: one embedding of all samples,
coloured by population, by sample and by each patient covariate.

## Usage

``` r
fig_umap_overview(
  cells,
  outfile,
  panel_label = "",
  covariates = NULL,
  feature_cols = character(0),
  width = 15,
  height = 11,
  dpi = 300,
  colors = fcs_colors()
)
```

## Arguments

- cells:

  data.frame with umap_1, umap_2, population_label, sample_id and
  optionally covariate columns.

- outfile:

  Path to write the figure to.

- panel_label:

  Marker-panel name added to the figure title; empty for none. Default
  `""`.

- covariates:

  NULL (default) to find the covariates in the joined table, or a
  character vector that names them.

  By default every column of the sample sheet or patient table that
  varies between cells is drawn. Coordinates, gate columns and marker
  intensities are excluded.

- feature_cols:

  The feature cols. Default `character(0)`.

- width:

  Figure width in inches. Default `15`.

- height:

  Figure height in inches. Default `11`.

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

the composed patchwork object (also written to `outfile`).

## Examples

``` r
set.seed(1)
x <- example_cohort()
out <- tempfile(fileext = ".png")
p <- fig_umap_overview(
    x$cells,
    out,
    covariates = c("cohort", "day"),
    dpi = 100
)
#> [fig] wrote /tmp/RtmpBfYHbu/file1b1d53bec0d3.png
file.exists(out)
#> [1] TRUE
```
