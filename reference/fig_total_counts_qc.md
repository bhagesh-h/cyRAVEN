# Sanity figure for externally supplied total cell counts

The axis is logarithmic. A value entered in the wrong unit is off by a
factor of a thousand or more and stands out there, while on a linear
axis it would flatten all other values.

## Usage

``` r
fig_total_counts_qc(
  tc,
  outfile,
  group_of = NULL,
  all_samples = NULL,
  panel_label = ""
)
```

## Arguments

- tc:

  Matched total counts from
  [`load_total_counts()`](https://bhagesh-h.github.io/cyRAVEN/reference/load_total_counts.md).

- outfile:

  Destination PNG.

- group_of:

  Optional named vector, sample_id -\> group.

- all_samples:

  Optional character vector of every sample in the run, so that samples
  without a total can be named.

- panel_label:

  Marker-panel name added to the title; empty for none. A multi-panel
  run writes one of these per panel, and without the label in the image
  the two are distinguishable only by filename, which fails the moment
  either is pasted into a slide or a report. Same convention as
  [`fig_umap_overview()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_umap_overview.md)
  and
  [`fig_group_comparison()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_group_comparison.md).

## Value

invisibly, `outfile`, or `NULL` when there was nothing to draw.
