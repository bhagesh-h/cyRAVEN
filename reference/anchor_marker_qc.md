# How far the anchors' batches lie apart, before and after the maps

How far the anchors' batches lie apart, before and after the maps

## Usage

``` r
anchor_marker_qc(values, anchors, batch, fit)
```

## Arguments

- values:

  list of anchor matrices, transformed and uncorrected.

- anchors:

  the rows of
  [`anchor_samples()`](https://bhagesh-h.github.io/cyRAVEN/reference/anchor_samples.md)
  they belong to, same order.

- batch:

  batch of each.

- fit:

  result of
  [`fit_anchor_maps()`](https://bhagesh-h.github.io/cyRAVEN/reference/fit_anchor_maps.md).

## Value

data.frame, one row per donor and marker: `role`, `batches`,
`emd_before` and `emd_after` (mean Earth Mover's distance over the pairs
of batches), `emd_before_over_mad` (by the donor's median MAD, so
markers compare) and `change_pct`. Only the held-out rows test the maps:
those of the fit are near zero by construction.
