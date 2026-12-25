# Paired / repeated-measures abundance test

For paired samples (before and after treatment, several timepoints,
matched donors), compares the conditions within each pair.

## Usage

``` r
stats_paired_comparison(
  freq,
  pair_of,
  cond_of,
  reference = NULL,
  value_col = NULL,
  min_pairs = 3L
)
```

## Arguments

- freq:

  Population frequency table, one row per sample x population.

- pair_of:

  named vector sample_id -\> pairing unit (donor)

- cond_of:

  named vector sample_id -\> condition (timepoint / arm)

- reference:

  The group every other group is compared against.

- value_col:

  Column to test or plot instead of the default measure.

- min_pairs:

  Minimum complete pairs before a paired test is attempted. Default
  `3L`.

## Value

a data.frame with one row per population and condition compared with the
reference: number of pairs, medians, median paired difference,
matched-pairs rank-biserial correlation, signed-rank p-value, Friedman
p-value over all conditions and the BH-adjusted p-value. `NULL` when no
comparison has `min_pairs` pairs.

## Details

The pairing cannot be read from an FCS file, so the test runs only when
–paired-column names a column. Incomplete pairs are counted and
reported.

Two conditions are compared with the Wilcoxon signed-rank test, three or
more with the Friedman test.

## Examples

``` r
set.seed(1)
x <- example_cohort()
# the eight samples as four patients, each sampled before and after treatment
ids <- x$samples$sample_id
pair_of <- setNames(rep(c("P1", "P2", "P3", "P4"), each = 2), ids)
cond_of <- setNames(rep(c("before", "after"), 4), ids)
stats_paired_comparison(x$freq, pair_of, cond_of, reference = "before")
#>    population         measure reference_condition comparison_condition n_pairs
#> 1     B cells pct_of_cd45_pos              before                after       4
#> 2 CD4 T cells pct_of_cd45_pos              before                after       4
#> 3 CD8 T cells pct_of_cd45_pos              before                after       4
#> 4   Monocytes pct_of_cd45_pos              before                after       4
#>   n_incomplete_pairs_dropped median_reference median_comparison
#> 1                          0         13.83693          15.15754
#> 2                          0         35.52576          19.33439
#> 3                          0         18.27280          23.48389
#> 4                          0         22.60226          28.76943
#>   median_paired_difference rank_biserial                          test p_value
#> 1                 1.502090             1 Wilcoxon signed-rank (paired)   0.125
#> 2               -16.558302            -1 Wilcoxon signed-rank (paired)   0.125
#> 3                 5.547195             1 Wilcoxon signed-rank (paired)   0.125
#> 4                 6.119222             1 Wilcoxon signed-rank (paired)   0.125
#>   p_omnibus_friedman p_adj_BH significant_raw significant_BH
#> 1                 NA    0.125           FALSE          FALSE
#> 2                 NA    0.125           FALSE          FALSE
#> 3                 NA    0.125           FALSE          FALSE
#> 4                 NA    0.125           FALSE          FALSE
```
