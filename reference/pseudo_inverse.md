# Moore-Penrose pseudo-inverse from the singular value decomposition

Singular values below `tol` times the largest are treated as zero, the
rule MASS::ginv() uses, so the hotspot matrix equals AutoSpectral's
without a dependency on MASS.

## Usage

``` r
pseudo_inverse(X, tol = sqrt(.Machine$double.eps))
```

## Arguments

- X:

  numeric matrix

- tol:

  relative tolerance

## Value

the pseudo-inverse
