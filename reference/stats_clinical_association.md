# Clinical variables against population frequencies and marker intensities

Marker intensity is tested within a population, as in a
differential-state test (diffcyt-DS, Weber et al. 2019;
[`stats_marker_state()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_marker_state.md)).
Each pair of population and marker is one test, with the key
`"<population>, <marker>"`. The pipeline passes the pairs of
functional_markers.csv, or population_marker_mfi.csv where no functional
block applies.

## Usage

``` r
stats_clinical_association(
  freq,
  mfi = NULL,
  clin = list(),
  patient_of = NULL,
  value_col = NULL,
  min_n = 4L
)
```

## Arguments

- freq:

  population_frequencies table.

- mfi:

  per-sample marker medians by population, with `sample_id`,
  `population`, `marker` and `median_asinh` (functional_markers.csv or
  population_marker_mfi.csv), optional.

- clin:

  named list of clinical variables, sample_id -\> value.

- patient_of:

  named vector sample_id -\> patient_id, used to report an association
  at the donor level where a variable is a property of the donor rather
  than of the acquisition. NULL treats every row as its own subject.

- value_col:

  the frequency column to use.

- min_n:

  fewest samples for a test.

## Value

list(populations, markers)

## Examples

``` r
set.seed(1)
x <- example_cohort()
clin <- list(
    age_years = setNames(x$samples$age_years, x$samples$sample_id),
    crp = setNames(
        rnorm(8, 20 + 60 * (x$samples$cohort == "patient"), 8),
        x$samples$sample_id
    )
)
a <- stats_clinical_association(x$freq, x$mfi, clin)
head(a$populations)
#>    variable  population    kind     test n   unit n_patients repeated_measures
#> 3 age_years CD8 T cells numeric Spearman 8 sample          8             FALSE
#> 2 age_years CD4 T cells numeric Spearman 8 sample          8             FALSE
#> 4 age_years   Monocytes numeric Spearman 8 sample          8             FALSE
#> 1 age_years     B cells numeric Spearman 8 sample          8             FALSE
#> 5       crp     B cells numeric Spearman 8 sample          8             FALSE
#> 7       crp CD8 T cells numeric Spearman 8 sample          8             FALSE
#>   estimate effect signed  ci_low ci_high     p_value levels_or_range
#> 3   0.4286    rho   TRUE -0.4485  1.0000 0.299206349        42 to 64
#> 2  -0.3810    rho   TRUE -0.9231  0.7216 0.359871032        42 to 64
#> 4   0.3810    rho   TRUE -0.5556  0.9259 0.359871032        42 to 64
#> 1   0.2143    rho   TRUE -0.8422  1.0000 0.619097222        42 to 64
#> 5   0.9286    rho   TRUE  0.6154  1.0000 0.002232143  15.44 to 89.49
#> 7   0.7857    rho   TRUE  0.2099  1.0000 0.027926587  15.44 to 89.49
#>      p_adj_BH significant_BH underpowered
#> 3 0.479828042          FALSE         TRUE
#> 2 0.479828042          FALSE         TRUE
#> 4 0.479828042          FALSE         TRUE
#> 1 0.619097222          FALSE         TRUE
#> 5 0.008928571           TRUE         TRUE
#> 7 0.049007937           TRUE         TRUE
```
