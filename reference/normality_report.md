# Normality and equal-variance evidence, per population and group

The diagnostics behind cyRAVEN's use of rank tests. One Shapiro-Wilk per
population per group, plus one Brown-Forsythe per population across
groups.

## Usage

``` r
normality_report(
  freq,
  group_of,
  value_col = "pct_of_cd45_pos",
  transform = "logit"
)
```

## Arguments

- freq:

  Long data frame with `sample_id`, `population` and a value column.

- group_of:

  Named character vector, sample id -\> group.

- value_col:

  Column holding the per-sample value.

- transform:

  the scale the parametric tests use, passed to
  [`parametric_scale()`](https://bhagesh-h.github.io/cyRAVEN/reference/parametric_scale.md):
  the tests here are run on it (column `tested_on`), so they are
  evidence about the t-test and ANOVA actually run. Default `"logit"`,
  as
  [`parametric_group_tests()`](https://bhagesh-h.github.io/cyRAVEN/reference/parametric_group_tests.md).

## Value

data.frame, or NULL when there is nothing testable.
