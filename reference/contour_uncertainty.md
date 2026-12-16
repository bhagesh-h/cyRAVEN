# Bootstrap spread of a contour's population frequencies

The cluster, its number and its contour are all estimated from the
parent's cells, so each replicate repeats every step (Efron & Tibshirani
1993, ch. 6): it resamples the parent's cells with replacement, fits the
mixture with K chosen again by BIC, chooses the cluster again, and
applies that contour to the sample's cells. `score` turns a replicate's
contour levels into the populations' percentages, and the standard
deviation over replicates is each population's term. As for a pair cut's
direction, replicates hold at most `max_events` cells and the spread is
not rescaled when the parent is larger.

## Usage

``` r
contour_uncertainty(
  x,
  y,
  scope,
  set,
  score,
  K_full = NA_integer_,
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

- set:

  the contour's settings.

- score:

  `function(levels)` returning named population percentages.

- K_full:

  the number of clusters the full fit chose.

- B:

  replicates. Default 100.

- seed:

  seed of the local stream.

- max_events:

  cells per replicate at most. Default 20000.

## Value

list(u (named, percentage points), u_inside (spread of the share of the
parent inside the contour, percentage points), k_same_rate (share of
replicates choosing the full fit's K), fit_rate (share of replicates
that could be fitted), n_events, basis).
