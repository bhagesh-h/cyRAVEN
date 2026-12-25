# Turn `contour:` keys of a specification into conditions on derived channels

Called by
[`resolve_population_parents()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_population_parents.md).
Each `contour:` becomes the key
[`contour_key()`](https://bhagesh-h.github.io/cyRAVEN/reference/contour_key.md)
names (with " in " under `parent:`), required `below` its `level`; the
markers and settings of every contour channel are kept in attribute
`contours`.

## Usage

``` r
translate_contour_conditions(spec)
```

## Arguments

- spec:

  population specification as read from YAML.

## Value

the specification with `contour:` keys replaced, attribute `contours`.
