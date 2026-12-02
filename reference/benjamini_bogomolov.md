# Two-stage FDR over families: Benjamini and Bogomolov (2014)

Each family's Simes p; BH over the families; within each of the R
selected families of F, BH-adjusted p-values scaled by F / R (so
comparing them with q is BH at q R / F). Rows of unselected families are
NA.

## Usage

``` r
benjamini_bogomolov(p, family, q = 0.05)
```

## Arguments

- p:

  p-values.

- family:

  family label per p-value.

- q:

  the level the families are selected at. Default 0.05.

## Value

adjusted p-values, NA outside the selected families.
