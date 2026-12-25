# Precision, recall and F1 for a binary gate

Recall is measured against `n_target_total`, the size of the original
population, so in a hierarchy it includes the cells lost at earlier
levels.

## Usage

``` r
gate_metrics(inside, y, n_target_total = sum(y == 1))
```

## Arguments

- inside:

  logical, gate membership

- y:

  0/1 target indicator

- n_target_total:

  denominator for recall

## Value

named numeric vector
