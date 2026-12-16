# Percentile bootstrap interval for Cliff's delta, stratified by group

Each arm is resampled within itself, so every resample keeps both groups
and their sizes, as the clinical associations do. Below `min_arm` values
in either arm no interval is claimed: an arm of two has three distinct
resamples. The draws come from a fixed local seed and leave the global
RNG stream untouched.

## Usage

``` r
cliff_delta_ci(a, b, B = 2000L, min_arm = 4L, seed = 42L)
```

## Arguments

- a, b:

  the two groups' values (reference, comparison).

- B:

  resamples. Default 2000L.

- min_arm:

  fewest values per arm for an interval. Default 4L.

- seed:

  seed for the local RNG stream. Default 42L.

## Value

c(low, high), the 2.5th and 97.5th percentiles, or NAs.
