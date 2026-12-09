# Residual spillover slope of one ordered pair, on the linear scale

Residual spillover slope of one ordered pair, on the linear scale

## Usage

``` r
residual_slope_pair(
  xl,
  yl,
  thr_s,
  thr_r,
  max_passes = 3L,
  tolerance = 0.05,
  max_events = 5000L,
  min_events = 200L
)
```

## Arguments

- xl, yl:

  source and receiver on the linear scale

- thr_s, thr_r:

  the cuts on the linear scale

- max_passes, tolerance:

  mask iteration limits

- max_events:

  cap on receiver-negative events fitted; every source-positive is kept
  and the source-negative bulk subsampled

- min_events:

  fewest events a fit needs

## Value

c(slope, se, coverage)
