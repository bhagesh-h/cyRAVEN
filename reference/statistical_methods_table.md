# The methods catalogue

Lists the tests that are commonly reported in immunophenotyping and
cytometry, whether this run used them, and why. Written on every run.

## Usage

``` r
statistical_methods_table(
  n_groups = NA_integer_,
  paired = FALSE,
  n_tests = NA_integer_,
  ran = list()
)
```

## Arguments

- n_groups:

  Number of group levels compared, or NA.

- paired:

  Whether a paired comparison was written.

- n_tests:

  Number of tests corrected together, or NA.

- ran:

  Named list of logicals saying which analyses wrote output:
  `group_tests`, `parametric`, `compositional`, `uncertainty`,
  `normality`, `batch`, `confounding`, `rank_ancova`, `edger`,
  `shared_day`, `mixed`. An absent entry takes the value a grouped run
  with the default options has.

## Value

data.frame.

## Details

A method is listed as used only when this run wrote its result, which
`ran` records from the files. The parametric tests are written by
default beside the rank tests (parametric_tests.csv, posthoc_tests.csv)
and are listed as secondary results.
