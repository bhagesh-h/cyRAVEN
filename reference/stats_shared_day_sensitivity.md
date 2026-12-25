# Group differences restricted to acquisition days that hold both groups

For each group against the reference and each population: the van
Elteren test over the days holding both, the median of within-day
differences (group minus reference), the median of all differences
without stratification for comparison, and the smallest p the days'
arrangements can give at all (with three days of one control each,
0.125). BH across populations within a comparison. A group sharing no
day with the reference gets one row saying so.

## Usage

``` r
stats_shared_day_sensitivity(
  freq,
  day_of,
  group_of,
  reference,
  n_perm = 9999L,
  max_exact = 20000L,
  seed = 42L
)
```

## Arguments

- freq:

  population frequency table

- day_of:

  named vector, sample id to acquisition day

- group_of:

  named vector, sample id to group

- reference:

  reference group

- n_perm, max_exact:

  see
  [`van_elteren_test()`](https://bhagesh-h.github.io/cyRAVEN/reference/van_elteren_test.md)

- seed:

  RNG seed; the global stream is restored on exit

## Value

data frame, or NULL when there is nothing to compare

## Examples

``` r
set.seed(1)
x <- example_cohort()
stats_shared_day_sensitivity(
    x$freq,
    x$batch_of,
    x$group_of,
    reference = "control"
)
#>           comparison  population    measure n_days n_group n_reference
#> 1 patient vs control     B cells % of CD45+      2       4           4
#> 2 patient vs control CD4 T cells % of CD45+      2       4           4
#> 3 patient vs control CD8 T cells % of CD45+      2       4           4
#> 4 patient vs control   Monocytes % of CD45+      2       4           4
#>   n_group_all n_reference_all diff_shared_days diff_all_samples p_shared_days
#> 1           4               4            1.319            1.319       0.05556
#> 2           4               4          -16.370          -16.370       0.05556
#> 3           4               4            5.054            4.981       0.05556
#> 4           4               4            5.914            6.228       0.05556
#>     p_adj min_attainable_p method
#> 1 0.05556           0.0556  exact
#> 2 0.05556           0.0556  exact
#> 3 0.05556           0.0556  exact
#> 4 0.05556           0.0556  exact
#>                                                   note
#> 1 no arrangement of these days can give p below 0.0556
#> 2 no arrangement of these days can give p below 0.0556
#> 3 no arrangement of these days can give p below 0.0556
#> 4 no arrangement of these days can give p below 0.0556
```
