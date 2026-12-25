# Draw a subsample that preserves sparse regions of marker space

Draw a subsample that preserves sparse regions of marker space

## Usage

``` r
draw_subsample_rare(gated_idx, X, n_take, seed = 1L, k = 20L)
```

## Arguments

- gated_idx:

  Integer indices of gated cells.

- X:

  feature matrix for those cells, in the same row order

- n_take:

  Number of cells to draw.

- seed:

  Random seed. The stream is restored afterwards.

- k:

  neighbour rank for
  [`density_weights()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_weights.md)

## Value

list(idx = drawn indices, weight = sampling weight per drawn cell)

## Examples

``` r
set.seed(1)
X <- rbind(matrix(rnorm(2000), ncol = 2), matrix(rnorm(40, 8), ncol = 2))
d <- draw_subsample_rare(seq_len(nrow(X)), X, n_take = 200)
sum(d$idx > 1000) # rare cells among the 200 drawn, of 20
#> [1] 20
```
