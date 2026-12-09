# Inverse-density sampling weights in marker space

The k-nearest-neighbour density estimate in d dimensions is f = k / (n
V_d r_k^d), with r_k the distance to the k-th neighbour, so the inverse
density is proportional to r_k^d. That, not r_k, is the weight: r_k
alone is the d-th root of the inverse density, which with 13 markers
would draw a population 100 times sparser only 1.4 times more often. The
estimate's relative error is about 1/sqrt(k) whatever d is, because
r_k^d is a volume. Weights are returned scaled so their largest is 1.
Distances are computed on a bounded random reference subset rather than
between all pairs, which makes the cost linear in cells rather than
quadratic.

## Usage

``` r
density_weights(X, k = 20L, n_ref = 2000L, seed = 1L)
```

## Arguments

- X:

  numeric matrix of features, one row per cell

- k:

  neighbour rank used for the density estimate

- n_ref:

  reference cells the distances are measured against

- seed:

  seed for the local RNG stream, which is restored on exit

## Value

numeric vector of non-negative weights, one per row of `X`
