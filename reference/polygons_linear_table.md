# The same polygons as a plain table in linear units

The format anyone can read without an XML parser, and the one to use
when redrawing the gate by hand at the instrument. Carries both scales
side by side, so a vertex can be checked against the figure it came
from.

## Usage

``` r
polygons_linear_table(
  polygons,
  transform,
  id_col = "label",
  x_col = "x_transformed",
  y_col = "y_transformed",
  n_per_edge = 24L
)
```

## Arguments

- polygons:

  a polygons table from
  [`explain_external_labels()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_external_labels.md)
  or
  [`explain_unmatched_clusters()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_unmatched_clusters.md)

- transform:

  the transform object the run used

- id_col:

  column naming the strategy each row belongs to

- x_col, y_col:

  columns holding the vertex coordinates

- n_per_edge:

  edge subdivision passed to
  [`polygon_to_linear()`](https://bhagesh-h.github.io/cyRAVEN/reference/polygon_to_linear.md),
  for `space = "linear"`

## Value

a data.frame, or NULL

## Examples

``` r
polygon <- data.frame(
    label = "CD4 T cells",
    depth = 1,
    vertex = 1:4,
    marker_x = "CD3",
    marker_y = "CD4",
    x_transformed = c(2, 6, 6, 2),
    y_transformed = c(2, 2, 6, 6)
)
tr <- make_transform("arcsinh", cofactor = 150)
polygons_linear_table(polygon, tr, n_per_edge = 2)
#>      strategy depth marker_x marker_y vertex   x_linear   y_linear
#> 1 CD4 T cells     1      CD3      CD4      1   544.0291   544.0291
#> 2 CD4 T cells     1      CD3      CD4      2  4093.4876   544.0291
#> 3 CD4 T cells     1      CD3      CD4      3 30256.9736   544.0291
#> 4 CD4 T cells     1      CD3      CD4      4 30256.9736  4093.4876
#> 5 CD4 T cells     1      CD3      CD4      5 30256.9736 30256.9736
#> 6 CD4 T cells     1      CD3      CD4      6  4093.4876 30256.9736
#> 7 CD4 T cells     1      CD3      CD4      7   544.0291 30256.9736
#> 8 CD4 T cells     1      CD3      CD4      8   544.0291  4093.4876
```
