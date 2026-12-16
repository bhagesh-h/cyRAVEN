# Each cell's contour level under a fitted cluster

The share of the cluster lying inside the contour through the cell,
pf(d^2 / 2, 2, nu); a cell is inside the gate when it is below the
contour's `level`. Cells without both values get 1 (outside).

## Usage

``` r
contour_levels(fit, x, y)
```

## Arguments

- fit:

  a
  [`contour_fit()`](https://bhagesh-h.github.io/cyRAVEN/reference/contour_fit.md)
  result with `ok`.

- x, y:

  the two markers' values for every cell.

## Value

numeric vector.
