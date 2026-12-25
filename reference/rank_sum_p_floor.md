# Smallest two-sided p a rank-sum test can produce at these group sizes

A Wilcoxon rank-sum test has `choose(n1 + n2, n1)` equally likely rank
arrangements, so the smallest two-sided p is `2 / choose(n1 + n2, n1)`.
For groups of 4 and 5 this is 0.016. After correction for a dozen
populations no result can then reach 0.05, however clearly the groups
differ. The volcano plot draws this limit.

## Usage

``` r
rank_sum_p_floor(n1, n2)
```

## Arguments

- n1, n2:

  group sizes.

## Value

one number, or `NA` when a group is empty.
