# The point a pair line turns about when its direction is varied

A `pair_corner` line passes through the corner of the two markers' cuts
by construction, and keeps doing so at any direction. Any other line
turns about its point nearest the parent's median, the origin of the
scaled plane.

## Usage

``` r
pair_anchor(pp, t, source, tx = NA_real_, ty = NA_real_)
```

## Arguments

- pp:

  the
  [`pair_projection()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_projection.md)
  result (without values is fine).

- t:

  the cut on the projection.

- source:

  the cut's source.

- tx, ty:

  the two markers' CD45+ cuts (used for `pair_corner`).

## Value

the anchor in the scaled plane, numeric(2).
