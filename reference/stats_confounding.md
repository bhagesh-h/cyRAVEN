# Test covariates for confounding with the study group

A categorical covariate is compared between cohorts with Fisher's exact
test, which remains valid for the small counts of such tables, and a
numeric one with Kruskal-Wallis.

## Usage

``` r
stats_confounding(
  freq,
  patients,
  smap,
  group_of,
  covariates = c("age", "sex"),
  value_col = NULL,
  min_n = 3L
)
```

## Arguments

- freq:

  population_frequencies table

- patients:

  patient table (patient_id + the covariates)

- smap:

  sample map (sample_id -\> patient_id)

- group_of:

  named vector sample_id -\> cohort

- covariates:

  column names in `patients` to examine

- value_col:

  outcome column in `freq`; defaults to the abundance measure

- min_n:

  Minimum samples per group before a test is attempted. Default `3L`.

## Value

data.frame; rows with population = NA carry the covariate-vs-cohort
balance test, the rest carry covariate-vs-outcome association

## Details

The association with the outcome is taken within cohorts, because a
confounder is associated with the outcome conditional on the exposure
(Rothman, Greenland & Lash 2008, Modern Epidemiology, 3rd ed.). Across
the pooled cohorts every unbalanced covariate would follow a true group
difference: in simulations with a group effect and no effect of age, the
pooled Spearman test called age a confounder in 199 of 200 cohorts.

For a numeric covariate it is a partial Spearman correlation: the ranks
less the mean rank of each cohort, tested on n - 2 - (k - 1) degrees of
freedom, as in ppcor. For a categorical covariate it is a rank F test of
the covariate after the cohort term. Where a covariate and the cohort
hardly overlap the test has little power, because the design cannot
separate them.

## Examples

``` r
set.seed(1)
x <- example_cohort()
patients <- data.frame(
    patient_id = x$samples$patient_id,
    age = x$samples$age_years,
    sex = x$samples$sex
)
s <- stats_confounding(x$freq, patients, x$samples, x$group_of)
head(s)
#>   covariate  population           comparison                            test
#> 1       age        <NA>  covariate vs cohort                  Kruskal-Wallis
#> 6       sex        <NA>  covariate vs cohort        Fisher exact (simulated)
#> 4       age CD8 T cells covariate vs outcome partial Spearman, within cohort
#> 3       age CD4 T cells covariate vs outcome partial Spearman, within cohort
#> 5       age   Monocytes covariate vs outcome partial Spearman, within cohort
#> 2       age     B cells covariate vs outcome partial Spearman, within cohort
#>      rho   p_value n                                         note  p_adj_BH
#> 1     NA 0.4789261 8       by cohort: control=48.5 / patient=54.5 0.8209589
#> 6     NA 1.0000000 8         by cohort: control=2:2 / patient=2:2 1.0000000
#> 4  0.310 0.4988816 8 outcome = pct_of_cd45_pos; cohort held fixed 0.8209589
#> 3 -0.207 0.6567671 8 outcome = pct_of_cd45_pos; cohort held fixed 0.8209589
#> 5  0.207 0.6567671 8 outcome = pct_of_cd45_pos; cohort held fixed 0.8209589
#> 2 -0.155 0.7401454 8 outcome = pct_of_cd45_pos; cohort held fixed 0.8223837
#>   confounder_risk
#> 1                
#> 6                
#> 4                
#> 3                
#> 5                
#> 2                
```
