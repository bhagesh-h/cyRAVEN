# Figure for [`sample_ordination()`](https://bhagesh-h.github.io/cyRAVEN/reference/sample_ordination.md)

Figure for
[`sample_ordination()`](https://bhagesh-h.github.io/cyRAVEN/reference/sample_ordination.md)

## Usage

``` r
fig_sample_ordination(
  ord,
  outfile,
  group_of = NULL,
  batch_of = NULL,
  colors = fcs_colors()
)
```

## Arguments

- ord:

  its result.

- outfile:

  PNG path.

- group_of, batch_of:

  named vectors, sample id to group / batch, or NULL.

- colors:

  palette. Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

## Value

the plot, invisibly.
