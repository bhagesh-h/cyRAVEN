# Choose the direction across a two-marker boundary and project onto it

See the header of `R/pair-gates.R`.

## Usage

``` r
pair_projection(
  x,
  y,
  scope = rep(TRUE, length(x)),
  sign = c(1, 1),
  span = 40,
  step = 5,
  ...
)
```

## Arguments

- x, y:

  values of the two markers (analysis scale) for every cell.

- scope:

  logical mask of the cells the direction is chosen on.

- sign:

  signs of the two markers in the declared direction (first +1).

- span:

  degrees either side of the declared direction to try. Default 40.

- step:

  degrees between tried directions. Default 5.

- ...:

  passed to
  [`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md).

## Value

list(values (projection of every cell), angle_deg (in the scaled plane,
0 = first marker), declared_deg, at_limit (the chosen direction is at
the edge of the range tried: the deepest valley lies along one marker
more than along the declared diagonal, and a single-marker cut may
serve), rel_depth (of the chosen valley, NA when none),
n_angles_with_valley, centre, scale).
