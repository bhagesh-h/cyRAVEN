# Huber regression slope by iteratively reweighted least squares

Huber regression slope by iteratively reweighted least squares

## Usage

``` r
huber_line(x, y, k = 1.345, max_iter = 50L, tol = 1e-06, start = NULL)
```

## Arguments

- x, y:

  numeric vectors

- k:

  Huber tuning constant

- max_iter, tol:

  iteration limits

- start:

  optional c(intercept, slope) to start from

## Value

c(intercept, slope, se_slope)
