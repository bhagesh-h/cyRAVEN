# One UMAP per marker, pooled and split by every category present

Shows whether a marker is brighter, or located elsewhere, in one group.
`umap_<marker>.png` pools every sample, and
`umap_<marker>_by_<category>.png` splits it by one category. Every
category in the table is drawn, not only the group column; see
[`marker_facet_cols()`](https://bhagesh-h.github.io/cyRAVEN/reference/marker_facet_cols.md).

## Usage

``` r
fig_marker_umaps_by_group(
  cells,
  markers,
  outdir,
  group_col = NULL,
  panel_label = "",
  dpi = 170,
  colors = fcs_colors(),
  scale_label = "asinh intensity"
)
```

## Arguments

- cells:

  Data frame of embedded cells with `umap_1`, `umap_2`, the marker
  columns and any category columns.

- markers:

  Character vector of marker columns to draw.

- outdir:

  Directory to write into; created if absent.

- group_col:

  Category column to draw first, normally the run's `--group-column`.
  Further categories are detected automatically. NULL is fine: detection
  still runs. A column resolving to one level is skipped.

- panel_label:

  Marker-panel name added to each title; empty for none. Default `""`.

- dpi:

  Resolution in dots per inch. Default `170`.

- colors:

  Named list of colours; defaults to the package palette. Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

- scale_label:

  Name of the scale the intensities are on, the run's `transform$label`
  ("asinh intensity", "logicle intensity"). Default `"asinh intensity"`.

## Value

Character vector of the files written, invisibly.

## Details

Within a file all facets share one colour scale, clipped to the 1st to
99th percentile of the cells drawn, so a difference in colour is a
difference in intensity. The scale is not shared between files. The
density of points can be compared between facets because the embedding
draws the same number of cells from every sample where enough are
available; see
[`plan_subsample()`](https://bhagesh-h.github.io/cyRAVEN/reference/plan_subsample.md).

## Examples

``` r
set.seed(1)
x <- example_cohort()
files <- fig_marker_umaps_by_group(
    x$cells,
    c("CD3", "CD38"),
    tempfile("umaps"),
    group_col = "cohort",
    dpi = 100
)
#> [12:19:51]   [fig] umaps1b1d78b131c9/: 2 marker(s) pooled + split by cohort (2), day (2); 6 file(s)
basename(files)
#> [1] "umap_CD3.png"            "umap_CD3_by_cohort.png" 
#> [3] "umap_CD3_by_day.png"     "umap_CD38.png"          
#> [5] "umap_CD38_by_cohort.png" "umap_CD38_by_day.png"   
```
