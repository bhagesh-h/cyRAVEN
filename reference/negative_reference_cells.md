# Cells the configuration places outside every population positive for a marker

When every population defined with `m: above` (at the scope of all
cells) requires CD3 `below`, CD3+ cells are negative for `m`. Used by
[`negative_reference_cut()`](https://bhagesh-h.github.io/cyRAVEN/reference/negative_reference_cut.md)
and
[`valley_by_reference()`](https://bhagesh-h.github.io/cyRAVEN/reference/valley_by_reference.md).

## Usage

``` r
negative_reference_cells(m, x, thr, spec)
```

## Arguments

- m:

  the marker.

- x:

  matrix of the parent's events, on the analysis scale.

- thr:

  named cuts of this sample.

- spec:

  resolved specification.

## Value

NULL, or list(ref, from): a logical vector over the rows of `x` and the
excluding markers.
