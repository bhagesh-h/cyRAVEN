# Test each population's abundance between groups

For every population, compares each group with the reference group. With
three or more groups an omnibus test is reported as well.

## Usage

``` r
stats_group_comparison(
  freq,
  group_of,
  reference = NULL,
  min_n = 3L,
  measure = "auto",
  value_col = NULL
)
```

## Arguments

- freq:

  population_frequencies table

- group_of:

  named character vector sample_id -\> group label

- reference:

  the group all others are compared against (e.g. controls)

- min_n:

  minimum values per group for a test to be attempted: one per sample,
  or one per donor when `freq` went through
  [`donor_level()`](https://bhagesh-h.github.io/cyRAVEN/reference/donor_level.md)

- measure:

  Which abundance measure to use. Default `"auto"`.

- value_col:

  override the abundance measure: test this column instead of
  pct_of_cd45_pos/cells_per_ul. Used for tables shaped like `freq`
  (sample_id, population, ...) but carrying a different quantity, e.g.
  functional-marker pct_positive or a derived population ratio.

## Value

data.frame, one row per population x comparison. `n_reference` and
`n_comparison` are the values tested; `n_samples_reference` and
`n_samples_comparison` the samples behind them, larger where repeated
samples of a donor were reduced to one value.

## Details

Rank tests are used because the groups are small and cell abundances are
skewed, with outliers. The p-value of the Wilcoxon rank-sum test is
exact, also with ties (see
[`rank_sum_p()`](https://bhagesh-h.github.io/cyRAVEN/reference/rank_sum_p.md)).
The Kruskal-Wallis p-value comes from rank permutations when a group has
fewer than five donors, and from the chi-squared distribution otherwise
([`kruskal_p()`](https://bhagesh-h.github.io/cyRAVEN/reference/kruskal_p.md)).

Raw p-values and p-values adjusted by the method of Benjamini and
Hochberg are both written. With 24 tests and no true difference, 1.2 raw
p-values below 0.05 are expected, and the chance of at least one is 71%
if the tests are independent.

## Examples

``` r
set.seed(1)
x <- example_cohort()
s <- stats_group_comparison(x$freq, x$group_of, reference = "control")
s[, c(
    "population",
    "median_reference",
    "median_comparison",
    "p_value",
    "p_adj_BH"
)]
#>    population median_reference median_comparison    p_value   p_adj_BH
#> 1     B cells         13.83693          15.15754 0.02857143 0.02857143
#> 2 CD4 T cells         35.52576          19.33439 0.02857143 0.02857143
#> 3 CD8 T cells         18.27280          23.48389 0.02857143 0.02857143
#> 4   Monocytes         22.60226          28.76943 0.02857143 0.02857143
```
