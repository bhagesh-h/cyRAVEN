# The line of a pair cut in the two markers' own analysis units

The cut `t` on the projection is the line a x + b y = c.

## Usage

``` r
pair_line(pp, t)
```

## Arguments

- pp:

  a
  [`pair_projection()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_projection.md)
  result.

- t:

  the cut on the projection.

## Value

named numeric: a, b, c, and the line as y = intercept + slope x
(`slope`, `intercept`; NA when the line is vertical).
