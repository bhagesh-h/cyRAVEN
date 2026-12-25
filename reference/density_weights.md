# Inverse-density sampling weights in marker space

The k-nearest-neighbour density estimate in d dimensions is f = k / (n
V_d r_k^d), with r_k the distance to the k-th neighbour, so the inverse
density is proportional to r_k^d, which is the weight. With r_k alone
and 13 markers, a population 100 times sparser would be drawn only 1.4
times more often. The relative error of the estimate is about 1/sqrt(k)
for every d. The weights are scaled so that the largest is 1.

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

## Details

Distances are computed to a random reference subset of limited size, so
the time grows linearly with the number of cells.

## Examples

``` r
set.seed(1)
# 1000 common and 20 rare cells: the rare ones get larger weights
X <- rbind(matrix(rnorm(2000), ncol = 2), matrix(rnorm(40, 8), ncol = 2))
w <- density_weights(X)
tapply(w, rep(c("common", "rare"), c(1000, 20)), median)
#>      common        rare 
#> 0.004637343 0.824298758 
```
