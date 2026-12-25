# Bootstrap spread of the direction a pair cut chose

The direction is chosen from the data, so a bootstrap that resamples
only the projection at that direction leaves out a step of the
estimator; the bootstrap has to repeat every data-dependent step (Efron
& Tibshirani 1993, An Introduction to the Bootstrap, ch. 6). Each
replicate resamples the parent's cells and runs
[`pair_projection()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_projection.md)
again, centring and scaling included. With more than `max_events` parent
cells the replicates hold `max_events` cells and the spread is not
rescaled: how fast the chosen direction settles with the number of cells
is not known, so the reported spread is the one at `max_events` cells,
which overstates it for larger parents.

## Usage

``` r
pair_angle_uncertainty(
  x,
  y,
  scope,
  sign,
  B = 100L,
  seed = 42L,
  max_events = 20000L
)
```

## Arguments

- x, y:

  the two markers' values for every cell.

- scope:

  logical mask of the parent's cells.

- sign:

  the declared direction's signs, as in
  [`pair_projection()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_projection.md).

- B:

  replicates. Default 100.

- seed:

  seed of the local stream.

- max_events:

  cells per replicate at most. Default 20000.

## Value

list(u_angle (degrees), valley_rate (share of replicates in which some
direction had a valley), n_events, basis).
