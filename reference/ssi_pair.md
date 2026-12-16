# Secondary Stain Index of one ordered pair, on a sample's own cuts

Secondary Stain Index of one ordered pair, on a sample's own cuts

## Usage

``` r
ssi_pair(xs, ys, cut_s, cut_r, d, n_seg = 4L, min_events = 50L)
```

## Arguments

- xs:

  source values, ys receiver values (analysis scale)

- cut_s, cut_r:

  the sample's cuts for source and receiver

- d:

  band half-width from
  [`ssi_band()`](https://bhagesh-h.github.io/cyRAVEN/reference/ssi_band.md)

- n_seg:

  segments of the positive population

- min_events:

  events each merged segment and each population must hold

## Value

list(ssi, ssi_first, n_pos_last, n_neg, bright_from), NA when a
population is too small. `bright_from` is the source value at which the
brightest segment starts
