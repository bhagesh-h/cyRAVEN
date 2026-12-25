# Epsilon-squared, the rank effect size for Kruskal-Wallis

`H / (n - 1)`, the share of the rank variance that the grouping explains
(Tomczak & Tomczak 2014). It lies between 0 and 1 and has no sign,
because a variable with three or more levels has no direction. It has
its own column and is not drawn on the signed colour scale.

## Usage

``` r
clin_epsilon2(h, n)
```

## Arguments

- h:

  Kruskal-Wallis statistic.

- n:

  total number of observations.

## Value

one number between 0 and 1, or `NA`.
