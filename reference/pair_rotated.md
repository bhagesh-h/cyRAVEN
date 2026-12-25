# A pair line turned by `delta` degrees about its anchor

A pair line turned by `delta` degrees about its anchor

## Usage

``` r
pair_rotated(pp, x, y, anchor, delta)
```

## Arguments

- pp:

  the
  [`pair_projection()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_projection.md)
  result.

- x, y:

  the two markers' values for every cell.

- anchor:

  from
  [`pair_anchor()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_anchor.md).

- delta:

  degrees to add to the chosen direction.

## Value

list(values (projection of every cell at the new direction), threshold
(the cut through the anchor)).
