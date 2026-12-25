# The markers of a set of samples, with the channel and role of each

The markers of a set of samples, with the channel and role of each

## Usage

``` r
export_marker_table(reads, spec = NULL, blocks = NULL, tr = NULL)
```

## Arguments

- reads:

  per-sample reads, the samples of one panel

- spec:

  resolved population specification

- blocks:

  functional blocks

- tr:

  the panel's transform, see
  [`make_transform()`](https://bhagesh-h.github.io/cyRAVEN/reference/make_transform.md)

## Value

data.frame: `fcs_colname`, `antigen`, `marker_class`, `cofactor` (NA
unless the transform is arcsinh), `n_files` carrying the marker, and
`mixed`, TRUE when files measured it on different channels. See
[`common_channel()`](https://bhagesh-h.github.io/cyRAVEN/reference/common_channel.md)
