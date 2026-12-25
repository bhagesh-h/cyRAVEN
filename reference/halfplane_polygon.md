# Vertices of the polygon defined by an intersection of half-planes

Tests every pair of planes, at most 66 pairs at the default of 12
planes. Returns NULL when the region is empty or degenerate.

## Usage

``` r
halfplane_polygon(W, b, tol = 1e-09)
```

## Arguments

- W:

  2 x k matrix of normals

- b:

  length-k offsets

- tol:

  feasibility tolerance

## Value

matrix of vertices in draw order, or NULL
