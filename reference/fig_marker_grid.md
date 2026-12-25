# Marker-expression grid over the shared embedding

One small UMAP per marker, coloured by the transformed intensity. A
lineage marker should be bright in one coherent region. Markers that are
spread evenly over the map mean that the embedding is driven by noise.

## Usage

``` r
fig_marker_grid(
  cells,
  markers,
  outfile,
  panel_label = "",
  ncol = NULL,
  dpi = 300,
  panel_size = 2.5,
  colors = fcs_colors(),
  scale_label = "asinh intensity"
)
```

## Arguments

- cells:

  data.frame with umap_1/umap_2 plus one column per marker.

- markers:

  character vector of marker column names to render.

- outfile:

  Path to write the figure to.

- panel_label:

  Marker-panel name added to the figure title; empty for none. Default
  `""`.

- ncol:

  Number of panel columns; NULL computes one that keeps the canvas
  roughly square.

- dpi:

  Resolution in dots per inch. May be reduced automatically to respect
  the raster ceiling; see
  [`safe_ggsave()`](https://bhagesh-h.github.io/cyRAVEN/reference/safe_ggsave.md).
  Default `300`.

- panel_size:

  The panel size. Default `2.5`.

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

## Examples

``` r
set.seed(1)
x <- example_cohort()
out <- tempfile(fileext = ".png")
fig_marker_grid(x$cells, c("CD3", "CD4", "CD8", "CD19"), out, dpi = 100)
#> [fig] wrote /tmp/RtmpBfYHbu/file1b1d78aa184.png (4 markers)
file.exists(out)
#> [1] TRUE
```
