# Cliff's delta, the rank effect size for two groups

Reported beside every two-group p-value because a p-value on nine
samples says mostly how many samples there were.

## Usage

``` r
clin_cliff(a, b)
```

## Arguments

- a, b:

  numeric vectors.

## Value

one number between -1 and 1, or `NA` when a group is empty.
