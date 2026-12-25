# One sample's CD45+ cells, linear and transformed

Linear values are read from the original file and compensated as the run
compensated them. Transformed values are the run's own where it kept
them and are computed from the linear ones for markers no gate uses.

## Usage

``` r
export_sample_cells(
  rd,
  gate,
  pop,
  tr,
  markers,
  umap = NULL,
  external = NULL,
  cap = FALSE
)
```

## Arguments

- rd:

  the sample's read

- gate:

  its gate object

- pop:

  its scoring result

- tr:

  the panel's transform

- markers:

  result of
  [`export_marker_table()`](https://bhagesh-h.github.io/cyRAVEN/reference/export_marker_table.md)

- umap:

  optional data.frame with `file_event`, `umap_1`, `umap_2`

- external, cap:

  see
  [`filtered_source_frame()`](https://bhagesh-h.github.io/cyRAVEN/reference/filtered_source_frame.md)

## Value

list(ff, rows, linear, transformed, cells), `cells` with one row per
event: `file_event`, `population`, `umap_1`, `umap_2`, and `masks`, a
0/1 matrix with one column per population
