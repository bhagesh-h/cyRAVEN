# Standard uncertainty of a `pair_corner` cut, from the two markers' cuts

The corner cut is t = cos(a) (tx - cx) / sx + sin(a) (ty - cy) / sy, a
linear function of the two cuts, so its standard uncertainty follows
from theirs by the law of propagation for independent inputs (JCGM
100:2008, the GUM, eq. 10). Resampling the projection would treat it as
a valley cut, which it is not.

## Usage

``` r
pair_corner_u(pp, ux, uy)
```

## Arguments

- pp:

  the
  [`pair_projection()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_projection.md)
  result.

- ux, uy:

  standard uncertainties of the two markers' cuts.

## Value

numeric(1), NA when either is not finite.
