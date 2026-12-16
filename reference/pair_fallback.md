# A pair cut without a valley: the line through the two markers' own cuts

The tail rule and the quantile fallback describe the edge of a negative
population, and a projection across two markers has none: on monocytes
alone, the tail of the projection lies beyond every cell, and every
classical monocyte lands on the CD16+ side. Where the projection shows
no valley, the cut is instead the line at the chosen angle through the
corner where the two markers' CD45+ cuts meet – the corner of the
quadrant gate the two single-marker cuts would draw, turned to the
declared diagonal. It is still flagged for review: no density minimum
placed it.

## Usage

``` r
pair_fallback(rr, pp, tx, ty)
```

## Arguments

- rr:

  the cut resolved on the projection
  ([`resolve_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md)).

- pp:

  the
  [`pair_projection()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_projection.md)
  result.

- tx, ty:

  the two markers' CD45+ cuts.

## Value

`rr`, with `threshold` and `source` ("pair_corner") replaced when `rr`
came from the tail rule or the quantile fallback and both cuts are
finite; otherwise `rr` unchanged.
