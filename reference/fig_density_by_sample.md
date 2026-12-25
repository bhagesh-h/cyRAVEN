# Per-sample (or per-group) density comparison over the shared embedding

The two-dimensional density of the same embedding, side by side, shows
where a sample or group has more or fewer cells.
`facet_by = "sample_id"` (the default) gives the QC figure per sample;
the group column gives the comparison of the groups.

## Usage

``` r
fig_density_by_sample(
  cells,
  outfile,
  panel_label = "",
  facet_by = "sample_id",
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

- panel_label:

  Marker-panel name added to the figure title; empty for none. Default
  `""`.

- facet_by:

  any column present in `cells`, sample_id, cohort, or any other
  covariate the patient table carried through.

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
fig_density_by_sample(x$cells, out, facet_by = "cohort", dpi = 100)
#> [fig] wrote /tmp/RtmpBfYHbu/file1b1d57e35f44.png
file.exists(out)
#> [1] TRUE
```
