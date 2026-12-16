# Apply the anchor maps

Apply the anchor maps

## Usage

``` r
apply_anchor_maps(x, batch, fit)
```

## Arguments

- x:

  matrix, cells x markers.

- batch:

  batch of each cell.

- fit:

  result of
  [`fit_anchor_maps()`](https://bhagesh-h.github.io/cyRAVEN/reference/fit_anchor_maps.md).

## Value

`x` with the mapped markers replaced; cells of a batch without a map are
returned as they are.
