# Rank markers by how differently they are distributed in targets and the rest

Compares the median, the 1st and the 99th percentile, so a marker that
differs in spread and not in its centre is also found. Values are first
scaled to the unit interval, so that markers with a wider axis do not
rank higher.

## Usage

``` r
rank_gate_markers(X, y)
```

## Arguments

- X:

  n x m matrix of marker values

- y:

  0/1 target indicator

## Value

data.frame of marker and score, best first

## Examples

``` r
set.seed(1)
x <- example_cohort()
X <- as.matrix(x$cells[, c("CD3", "CD4", "CD8", "CD19", "CD14")])
rank_gate_markers(X, x$cells$population_label == "B cells")
#>   marker      score
#> 4   CD19 0.35967502
#> 1    CD3 0.20703288
#> 3    CD8 0.10384164
#> 2    CD4 0.10377621
#> 5   CD14 0.09318413
```
