# Levey-Jennings view of each marker's cut against acquisition date

The reference samples
[`drift_over_time()`](https://bhagesh-h.github.io/cyRAVEN/reference/drift_over_time.md)
used, as filled points, with their mean and mean +/- 2 SD (a
Levey-Jennings chart); every other sample as an open point, so a group
acquired outside the reference dates is visible as such.

## Usage

``` r
fig_drift_over_time(
  thr,
  dates,
  ref,
  outfile,
  stats = NULL,
  rule = "",
  y_label = "cut (analysis scale)",
  dpi = 200,
  colors = fcs_colors()
)
```

## Arguments

- thr:

  thresholds table

- dates:

  named `Date` vector

- ref:

  sample ids the trend was described on

- outfile:

  path of the PNG

- stats:

  the `table` from
  [`drift_over_time()`](https://bhagesh-h.github.io/cyRAVEN/reference/drift_over_time.md),
  for the facet labels

- rule:

  the selection rule, for the subtitle

- y_label:

  axis label

- dpi:

  resolution

- colors:

  palette from
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md)

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.
