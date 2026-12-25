# Batch diagnostic figure: the embedding coloured by batch, plus the LISI distribution against its permutation null

The scatter shows where batches separate. The LISI distribution shows
whether the separation is larger than expected by chance.

## Usage

``` r
fig_batch_diagnostic(
  cells,
  report,
  outfile,
  batch_col,
  facet_col = NULL,
  panel_label = "",
  dpi = 200,
  colors = fcs_colors()
)
```

## Arguments

- cells:

  Embedded cell table: one row per cell, carrying `umap_1`/`umap_2`,
  `sample_id`, `population_label` and one column per marker.

- report:

  The report.

- outfile:

  Path to write the figure to.

- batch_col:

  Column naming the acquisition batch.

- facet_col:

  Column of `cells` splitting the embedding panel into one UMAP per
  level, the timepoint, typically. NULL, or a column with fewer than two
  levels, draws the single pooled embedding. Default `NULL`.

- panel_label:

  Marker-panel name added to the figure title; empty for none. Default
  `""`.

- dpi:

  Resolution in dots per inch. May be reduced automatically to respect
  the raster ceiling; see
  [`safe_ggsave()`](https://bhagesh-h.github.io/cyRAVEN/reference/safe_ggsave.md).
  Default `200`.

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
r <- batch_mixing_report(
    x$cells,
    batch_col = "day",
    max_cells = 1000,
    n_perm = 5
)
out <- tempfile(fileext = ".png")
fig_batch_diagnostic(x$cells, r, out, batch_col = "day", dpi = 100)
#> [12:18:59] [fig] wrote /tmp/RtmpBfYHbu/file1b1d35335d56.png (iLISI 1.965 vs null 1.965, p = 1)
file.exists(out)
#> [1] TRUE
```
