# Test whether thresholds differ between groups

Test whether thresholds differ between groups

## Usage

``` r
stats_threshold_drift(thr, group_of, spec = NULL, min_n = 3L)
```

## Arguments

- thr:

  thresholds_used table (sample_id, marker, threshold, source)

- group_of:

  named vector sample_id -\> cohort

- spec:

  population spec, used to name which populations each flagged marker
  feeds into

- min_n:

  Minimum samples per group before a test is attempted. Default `3L`.

## Value

a data.frame with one row per marker: the group medians of the cut, the
gap between them relative to the spread within a group, the
Kruskal-Wallis p-value, its BH-adjusted value and `drift_flag`. `NULL`
when no marker could be tested.

## Examples

``` r
set.seed(1)
x <- example_cohort()
stats_threshold_drift(x$thresholds, x$group_of, spec = x$spec)
#>   marker n_samples n_groups median_gap_between_groups typical_within_group_sd
#> 6    CD8         8        2                    0.1338                  0.1172
#> 1   CD14         8        2                    0.1150                  0.1992
#> 2   CD19         8        2                    0.0625                  0.1538
#> 5    CD4         8        2                    0.0463                  0.1309
#> 4   CD38         8        2                    0.0616                  0.1153
#> 3    CD3         8        2                    0.1603                  0.1650
#>   gap_over_sd             medians_by_group groups_left_out dominant_source
#> 6        1.14 control=1.482; patient=1.615                          valley
#> 1        0.58 control=1.630; patient=1.515                          valley
#> 2        0.41 control=1.617; patient=1.554                          valley
#> 5        0.35 control=1.501; patient=1.547                          valley
#> 4        0.53 control=1.489; patient=1.551                          valley
#> 3        0.97 control=1.413; patient=1.573                          valley
#>             test   p_value                populations_using_this_marker
#> 6 Kruskal-Wallis 0.1166442                     CD4 T cells; CD8 T cells
#> 1 Kruskal-Wallis 0.4878256                                    Monocytes
#> 2 Kruskal-Wallis 0.6838658                                      B cells
#> 5 Kruskal-Wallis 0.6855157                     CD4 T cells; CD8 T cells
#> 4 Kruskal-Wallis 0.8849558                                             
#> 3 Kruskal-Wallis 0.8859557 B cells; CD4 T cells; CD8 T cells; Monocytes
#>    p_adj_BH drift_flag
#> 6 0.6998650           
#> 1 0.8859557           
#> 2 0.8859557           
#> 5 0.8859557           
#> 4 0.8859557           
#> 3 0.8859557           
```
