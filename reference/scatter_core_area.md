# The log10 area of the scatter core of one file

The log10 area of the scatter core of one file

## Usage

``` r
scatter_core_area(fsc, ssc, h = 0.25, n_max = 20000L, starts = 10L, seed = 1L)
```

## Arguments

- fsc, ssc:

  linear FSC-A and SSC-A values.

- h:

  share of events the core holds. Default 0.25.

- n_max:

  events used, an evenly spaced subset above it. Default 20000L.

- starts:

  random starts. Default 10L.

- seed:

  local seed; the global RNG stream is left untouched. Default 1L.

## Value

log10 of the core ellipse's area, or NA.
