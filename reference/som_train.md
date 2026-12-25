# Train a self-organising map on the marker matrix

Batch training: each epoch assigns every cell to its best-matching node,
then moves every node towards the weighted mean of the cells near it,
with a shrinking neighbourhood. The result does not depend on the order
of the cells and is reproducible for a given start.

## Usage

``` r
som_train(X, xdim = 10L, ydim = 10L, epochs = 10L, seed = 42L)
```

## Arguments

- X:

  numeric matrix, cells x markers, already scaled

- xdim, ydim:

  SOM grid dimensions

- epochs:

  training epochs

- seed:

  Random seed. The RNG stream is restored afterwards, so this cannot
  perturb later sampling. Default `42L`.

## Value

list(codes = nodes x markers prototypes, mapping = node per cell)
