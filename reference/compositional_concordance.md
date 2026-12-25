# Concordance between the raw-percentage test and the CLR test

For every population and comparison, whether the conclusion is the same
for the percentages and for the centred log-ratios. One word names which
of the four possible cases applies.

## Usage

``` r
compositional_concordance(
  raw_stats,
  clr_stats,
  alpha = 0.05,
  p_col = c("p_value", "p_adj_BH")
)
```

## Arguments

- raw_stats:

  The raw stats.

- clr_stats:

  The clr stats.

- alpha:

  Significance threshold. Default `0.05`.

- p_col:

  Which p-value column to compare on. Default
  `c("p_value", "p_adj_BH")`.

## Value

a data.frame with one row per population and comparison tested in both
tables: the two p-values, the two effect sizes, the group medians and a
`verdict`. `NULL` when the tables share no comparison.

## Examples

``` r
set.seed(1)
x <- example_cohort()
clr <- clr_frequencies(x$freq)
raw_stats <- stats_group_comparison(
    x$freq,
    x$group_of,
    reference = "control"
)
clr_stats <- stats_group_comparison(
    clr,
    x$group_of,
    reference = "control",
    value_col = "clr"
)
compositional_concordance(raw_stats, clr_stats)
#>    population comparison_group      p_raw median_reference median_comparison
#> 1     B cells          patient 0.02857143         13.83693          15.15754
#> 2 CD4 T cells          patient 0.02857143         35.52576          19.33439
#> 3 CD8 T cells          patient 0.02857143         18.27280          23.48389
#> 4   Monocytes          patient 0.02857143         22.60226          28.76943
#>   cliffs_delta_raw      p_clr cliffs_delta_clr               verdict p_column
#> 1                1 0.02857143                1 robust_to_composition  p_value
#> 2               -1 0.02857143               -1 robust_to_composition  p_value
#> 3                1 0.02857143                1 robust_to_composition  p_value
#> 4                1 0.02857143                1 robust_to_composition  p_value
#>   alpha
#> 1  0.05
#> 2  0.05
#> 3  0.05
#> 4  0.05
```
