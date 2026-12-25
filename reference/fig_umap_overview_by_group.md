# Combined + per-group UMAP small multiples

For each colouring of fig_umap_overview() (gated population, sample and
the covariates found, without the group column itself), one row of
facets: "All samples" first, then one facet per group with the cells of
that group.

## Usage

``` r
fig_umap_overview_by_group(
  cells,
  outfile,
  group_col,
  panel_label = "",
  covariates = NULL,
  feature_cols = character(0),
  dpi = 200,
  colors = fcs_colors()
)
```

## Arguments

- cells:

  data.frame with umap_1, umap_2, population_label, sample_id, and the
  resolved group column.

- outfile:

  Path to write the figure to.

- group_col:

  column in `cells` defining the groups (e.g. "cohort"). Returns NULL
  (writes nothing) when it resolves to fewer than 2 groups, there is
  nothing to compare side by side.

- panel_label:

  Marker-panel name added to the figure title; empty for none. Default
  `""`.

- covariates:

  Column names in the patient table to screen as confounders.

- feature_cols:

  The feature cols. Default `character(0)`.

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

## Details

Each row is one ggplot object with one colour scale and one legend. The
cells are repeated under the level "All samples", so a population keeps
its colour in every facet, also where it is missing from one group. All
facets share the same axes.

## Examples

``` r
set.seed(1)
x <- example_cohort()
out <- tempfile(fileext = ".png")
fig_umap_overview_by_group(x$cells, out, group_col = "cohort", dpi = 100)
#> [fig] wrote /tmp/RtmpBfYHbu/file1b1d7c747765.png (10 colouring(s) x 3 facets)
file.exists(out)
#> [1] TRUE
```
