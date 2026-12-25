# Subdivide polygon edges and return them in linear units

Subdivide polygon edges and return them in linear units

## Usage

``` r
polygon_to_linear(poly, transform, marker_x, marker_y, n_per_edge = 24L)
```

## Arguments

- poly:

  two-column matrix of vertices on the analysis scale

- transform:

  the transform object built by
  [`make_transform()`](https://bhagesh-h.github.io/cyRAVEN/reference/make_transform.md)

- marker_x, marker_y:

  marker names, needed for a per-marker transform

- n_per_edge:

  points inserted along each edge before inversion

## Value

two-column matrix of vertices in the units the FCS file stores

## Examples

``` r
tr <- make_transform("arcsinh", cofactor = 150)
square <- cbind(c(1, 4, 4, 1), c(1, 1, 4, 4))
polygon_to_linear(square, tr, "CD3", "CD4", n_per_edge = 2)
#>           [,1]      [,2]
#> [1,]  176.2802  176.2802
#> [2,]  907.5307  176.2802
#> [3,] 4093.4876  176.2802
#> [4,] 4093.4876  907.5307
#> [5,] 4093.4876 4093.4876
#> [6,]  907.5307 4093.4876
#> [7,]  176.2802 4093.4876
#> [8,]  176.2802  907.5307
```
