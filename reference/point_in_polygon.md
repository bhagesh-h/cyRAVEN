# Which points fall inside a polygon

Uses the winding number, which gives the same answer for a point on an
edge whatever the orientation of the polygon. Vectorised over points.

## Usage

``` r
point_in_polygon(xy, poly)
```

## Arguments

- xy:

  n x 2 matrix of points

- poly:

  m x 2 matrix of polygon vertices in order

## Value

logical vector
