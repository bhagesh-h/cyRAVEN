# Threshold-drift figure: per-sample cut for every marker, coloured by cohort

Threshold-drift figure: per-sample cut for every marker, coloured by
cohort

## Usage

``` r
fig_threshold_drift(
  thr,
  outfile,
  group_of,
  stats = NULL,
  reference = NULL,
  panel_label = "",
  dpi = 200,
  colors = fcs_colors(),
  y_label = "derived threshold (asinh intensity)"
)
```

## Arguments

- thr:

  The thr.

- outfile:

  Path to write the figure to.

- group_of:

  Named character vector mapping sample_id to group label.

- stats:

  Statistics table from the matching stats\_ function, used to annotate
  the figure.

- reference:

  The group every other group is compared against.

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

- y_label:

  Axis label naming the scale the cuts are on, e.g. the run's
  `transform$label`. Default `"derived threshold (asinh intensity)"`.

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.

## Examples

``` r
set.seed(1)
x <- example_cohort()
s <- stats_threshold_drift(x$thresholds, x$group_of, spec = x$spec)
out <- tempfile(fileext = ".png")
fig_threshold_drift(x$thresholds, out, x$group_of, stats = s, dpi = 100)
#> [12:20:05] [fig] wrote /tmp/RtmpBfYHbu/file1b1d58ce0cf8.png (6 markers, 0 flagged for drift)
file.exists(out)
#> [1] TRUE
```
