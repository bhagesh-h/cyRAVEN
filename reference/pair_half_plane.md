# The side of a pair line as a polygon in Gating-ML coordinates

The line a x + b y = c on the analysis scale
([`pair_line()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_line.md))
is, in Gating-ML coordinates X = x / ux and Y = y / uy, the line a ux
X + b uy Y = c. The side kept (`above`: a x + b y \> c) is clipped to a
square of half-width `big` around the origin, far beyond any transformed
value, by one Sutherland-Hodgman pass.

## Usage

``` r
pair_half_plane(ln, direction, ux, uy, big = 10000)
```

## Arguments

- ln:

  the
  [`pair_line()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_line.md)
  result.

- direction:

  "above" or "below".

- ux, uy:

  the two markers' units
  ([`gating_ml_scale()`](https://bhagesh-h.github.io/cyRAVEN/reference/gating_ml_scale.md)).

- big:

  half-width of the square.

## Value

two-column matrix of vertices, in order.
