# Cluster abundance as a cell number, beside the same cluster as a share

A cluster that changes in number but not in share belongs to a
compartment that changed in size. One that changes in share but not in
number stayed the same while other clusters changed.

## Usage

``` r
fig_absolute_vs_share(
  ab,
  outfile,
  group_of = NULL,
  max_clusters = Inf,
  share_col = NULL,
  panel_label = ""
)
```

## Arguments

- ab:

  Abundance table carrying a share column and cells_absolute.

- outfile:

  Destination PNG.

- group_of:

  Named vector, sample_id -\> group.

- max_clusters:

  Facet cap, largest populations first.

- share_col:

  The share column. Explore writes `pct_of_gated`, the declared run
  writes `pct_of_cd45_pos`; resolved rather than hard-coded so one
  figure serves both, and so a table carrying neither is skipped rather
  than drawn against a column of NULL.

## Value

invisibly, `outfile`, or `NULL` when there was nothing to draw.
