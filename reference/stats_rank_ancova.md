# Rank ANCOVA: group effect adjusted for covariates (exploratory)

Fits lm(rank(y) ~ covariates + group) per population and reports the
partial F test for `group`, the rank-transform approach of Conover and
Iman.

## Usage

``` r
stats_rank_ancova(
  freq,
  patients,
  smap,
  group_of,
  covariates = c("age", "sex"),
  value_col = NULL,
  min_resid_df = 5L,
  min_n = 3L
)
```

## Arguments

- freq:

  Population frequency table, one row per sample x population.

- patients:

  Patient metadata table, keyed by patient_id.

- smap:

  Sample map joining sample_id to patient_id.

- group_of:

  Named character vector mapping sample_id to group label.

- covariates:

  Column names in the patient table to screen as confounders. Default
  `c("age", "sex")`.

- value_col:

  Column to test or plot instead of the default measure.

- min_resid_df:

  Minimum residual degrees of freedom before a model is fitted. Default
  `5L`.

- min_n:

  Minimum samples per group before a test is attempted. Default `3L`.

## Value

a data.frame with one row per population: sample size, residual degrees
of freedom, F statistic and p-value of the group after adjustment for
the covariates, and the BH-adjusted p-value. `NULL` when no population
could be tested.

## Details

The output is labelled exploratory. The rank transform is not exact with
covariates, and its type I error drifts in small samples. If a covariate
is nearly collinear with the cohort, the adjusted estimate is an
extrapolation. No model is fitted when fewer than `min_resid_df`
residual degrees of freedom remain.

Read it together with stats_confounding(). If no covariate there is both
unbalanced and associated with the outcome, the adjusted and unadjusted
p-values should be similar. A large difference points to a problem of
the design.

## Examples

``` r
set.seed(1)
x <- example_cohort()
patients <- data.frame(
    patient_id = x$samples$patient_id,
    age = x$samples$age_years
)
stats_rank_ancova(
    x$freq,
    patients,
    x$samples,
    x$group_of,
    covariates = "age",
    min_resid_df = 4
)
#>    population         measure covariates n residual_df F_group p_group_adjusted
#> 1     B cells pct_of_cd45_pos        age 8           5  14.905       0.01187207
#> 2 CD4 T cells pct_of_cd45_pos        age 8           5  13.494       0.01439153
#> 4   Monocytes pct_of_cd45_pos        age 8           5  12.945       0.01557831
#> 3 CD8 T cells pct_of_cd45_pos        age 8           5  12.802       0.01590836
#>                                                            status   p_adj_BH
#> 1 EXPLORATORY - rank ANCOVA; compare with the unadjusted Wilcoxon 0.01590836
#> 2 EXPLORATORY - rank ANCOVA; compare with the unadjusted Wilcoxon 0.01590836
#> 4 EXPLORATORY - rank ANCOVA; compare with the unadjusted Wilcoxon 0.01590836
#> 3 EXPLORATORY - rank ANCOVA; compare with the unadjusted Wilcoxon 0.01590836
```
