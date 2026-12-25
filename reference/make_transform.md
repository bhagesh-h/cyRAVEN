# Build the intensity transform of a run

Returns an object with `fn(x, marker)`. All steps apply the transform
through this function, so they do not depend on the method.

## Usage

``` r
make_transform(
  method = c("arcsinh", "logicle", "none"),
  cofactor = NULL,
  logicle = NULL,
  per_marker = NULL
)
```

## Arguments

- method:

  "arcsinh", "logicle" or "none"

- cofactor:

  arcsinh cofactor (required for method = "arcsinh")

- logicle:

  named list of per-marker parameters from
  [`derive_logicle_pooled()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_logicle_pooled.md)
  (required for method = "logicle")

- per_marker:

  named numeric vector of arcsinh cofactors by marker, or NULL. A marker
  named here is transformed with its own cofactor; any other, and
  scatter, with `cofactor`. See
  [`derive_cofactor()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_cofactor.md).

## Value

list(method, fn, params, label)

## Examples

``` r
tr <- make_transform("arcsinh", cofactor = 150)
tr$label
#> [1] "asinh intensity"
y <- tr$fn(c(0, 150, 10000), "CD3")
y
#> [1] 0.0000000 0.8813736 4.8929085
tr$inv(y, "CD3")
#> [1]     0   150 10000
```
