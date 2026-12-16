# Fit the two-marker mixture and choose the declared cluster

See the header of `R/contour-gates.R`.

## Usage

``` r
contour_fit(x, y, scope = rep(TRUE, length(x)), set, min_events = 200L)
```

## Arguments

- x, y:

  values of the two markers (analysis scale) for every cell.

- scope:

  logical mask of the cells the mixture is fitted on.

- set:

  the contour's settings: `toward`, `level`, `k` (numbers of clusters
  tried), and optionally `nu` (fixed degrees of freedom; by default one
  value is estimated for all clusters).

- min_events:

  fewest cells a mixture is fitted on. Default 200.

## Value

list(ok, reason, K, k_at_max, bic, mu (numeric 2), sigma (2 x 2 scale
matrix), weight, nu, level, d2_cut, n_events, target) or, when no fit
was possible, list(ok = FALSE, reason).
