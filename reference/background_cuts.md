# The cuts an unstimulated well sets within each parent

The cuts an unstimulated well sets within each parent

## Usage

``` r
background_cuts(tmat, masks, spec, markers, q = 0.999, min_events = 1000L)
```

## Arguments

- tmat:

  the unstimulated well's transformed marker matrix.

- masks:

  its population masks, by name.

- spec:

  resolved specification (attribute `cut_scope`).

- markers:

  markers to cut this way (the functional-block markers).

- q:

  quantile of the unstimulated parent. Default 0.999.

- min_events:

  fewest parent events a cut is taken from. Default 1000: below that the
  99.9th percentile is the top event or two.

## Value

list keyed by parent, each a named numeric of cuts.
