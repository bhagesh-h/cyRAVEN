# Post-hoc comparisons for every population with more than two groups

Runs three tests: Games-Howell for unequal variances, Tukey HSD for
equal variances and Dunn's test for ranks. All three are written, and
the assumption columns of the parametric table say which one to read.

## Usage

``` r
posthoc_group_tests(
  freq,
  group_of,
  value_col = NULL,
  min_n = 3L,
  transform = "logit"
)
```

## Arguments

- freq, group_of, value_col, min_n:

  As in
  [`parametric_group_tests()`](https://bhagesh-h.github.io/cyRAVEN/reference/parametric_group_tests.md).

- transform:

  "logit" (default), "asin_sqrt" or "none".

## Value

data.frame, or NULL.
