# Align one marker's distribution across batches

For each batch, builds the monotone map that carries its quantiles onto
the reference quantiles, and applies it. Unlike a shift or a z-score
this corrects the shape of the distribution as well as its position, and
it keeps the order of the cells within a batch.

## Usage

``` r
align_quantiles(
  x,
  batch,
  probs = seq(0, 1, length.out = 101),
  goal = c("batch_mean", "cells"),
  goal_batches = NULL
)
```

## Arguments

- x:

  numeric vector for one marker, across all cells

- batch:

  batch label per cell

- probs:

  quantile grid used to build the map

- goal:

  "batch_mean" (default) or "cells"; see above.

- goal_batches:

  batches the goal is built from, or NULL for every batch; see
  [`align_within_groups()`](https://bhagesh-h.github.io/cyRAVEN/reference/align_within_groups.md)
  for why it is restricted.

## Value

numeric vector, corrected

## Details

The reference is the mean of the batches' quantiles, as in CytoNorm (Van
Gassen et al. 2020), so that a batch with many cells does not set the
scale. `goal = "cells"` uses the quantiles of all cells pooled instead.
