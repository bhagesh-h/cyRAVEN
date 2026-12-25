# The k nearest neighbours of every cell, for LISI

Exact Euclidean neighbours, a cell excluded from its own list, ties at
the boundary broken by index. Computed once and reused for the observed
labels and every permutation of them: the neighbours depend only on the
coordinates.

## Usage

``` r
lisi_neighbours(coords, k = 30L)
```

## Arguments

- coords:

  numeric matrix, one row per cell.

- k:

  neighbours. Default 30L.

## Value

integer matrix, n x k, or NULL when n \< 3.
