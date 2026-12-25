# Shares of events stained for any of some markers, below and above a cut

Each marker is cut on its own values at its lowest density minimum, or
without one at a tail gate above its negative mode; see
[`scatter_debris_test()`](https://bhagesh-h.github.io/cyRAVEN/reference/scatter_debris_test.md).

## Usage

``` r
stained_shares(lf, v, mat, max_events = 20000L)
```

## Arguments

- lf, v:

  as for
  [`scatter_debris_test()`](https://bhagesh-h.github.io/cyRAVEN/reference/scatter_debris_test.md).

- mat:

  matrix of marker values on the analysis scale, one column per marker.

- max_events:

  events used to place each marker's cut.

## Value

list(below, above, used), or NULL when no marker could be cut or nothing
above is stained.
