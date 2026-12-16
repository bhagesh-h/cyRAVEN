# One row of contour_cuts.csv from a fit

One row of contour_cuts.csv from a fit

## Usage

``` r
contour_fit_summary(fit)
```

## Arguments

- fit:

  a
  [`contour_fit()`](https://bhagesh-h.github.io/cyRAVEN/reference/contour_fit.md)
  result.

## Value

one-row data.frame: fitted, n_events, K, k_at_max, bic, cluster_weight,
centre_x/y, scale_xx/xy/yy (the t scale matrix), nu, level, d2_cut (the
squared Mahalanobis distance of the contour), target_x/y.
