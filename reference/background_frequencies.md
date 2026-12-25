# Background frequency and background-subtracted frequency

Background frequency and background-subtracted frequency

## Usage

``` r
background_frequencies(freq, bmap, scoped, spec)
```

## Arguments

- freq:

  frequency table: `sample_id`, `population`, `pct_of_cd45_pos`.

- bmap:

  [`background_map()`](https://bhagesh-h.github.io/cyRAVEN/reference/background_map.md)
  result.

- scoped:

  cuts within parents: `sample_id`, `marker`, `within`, `source`.

- spec:

  resolved specification.

## Value

`freq` with `background_sample`, `pct_background` (the same population
in the background well) and `pct_minus_background`, filled for
populations cut on a background in that sample; NA elsewhere and in the
background well itself.
