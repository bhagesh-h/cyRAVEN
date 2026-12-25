# Unsupervised-clustering figure: the embedding by cluster, next to the same embedding by gate label

The two panels show which clusters correspond to declared populations
and which do not.

## Usage

``` r
fig_unsupervised_clusters(
  cells,
  cluster,
  outfile,
  agreement = NULL,
  panel_label = "",
  dpi = 200,
  colors = fcs_colors()
)
```

## Arguments

- cells:

  Embedded cell table: one row per cell, carrying `umap_1`/`umap_2`,
  `sample_id`, `population_label` and one column per marker.

- cluster:

  Integer vector of cluster assignments, one per cell.

- outfile:

  Path to write the figure to.

- agreement:

  The agreement.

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
cluster <- kmeans(
    x$cells[, c("CD3", "CD4", "CD8", "CD19", "CD14")],
    6
)$cluster
out <- tempfile(fileext = ".png")
fig_unsupervised_clusters(x$cells, cluster, out, dpi = 100)
#> [12:20:27] [fig] wrote /tmp/RtmpBfYHbu/file1b1d7ae2cf14.png (6 clusters)
file.exists(out)
#> [1] TRUE
```
