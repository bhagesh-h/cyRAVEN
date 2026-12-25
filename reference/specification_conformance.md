# Test this run against a baseline

Compares the threshold of each marker with the baseline, relative to the
spread of that marker in the baseline, and does the same for the
population frequencies. The spread has a lower limit, so that a marker
whose baseline samples agreed closely does not fail on a small
difference.

## Usage

``` r
specification_conformance(
  thr_all,
  freq,
  spec,
  baseline,
  transform = "arcsinh",
  z_qualify = 3.5,
  z_fail = 6,
  transforms = NULL
)
```

## Arguments

- thr_all:

  this run's thresholds table

- freq:

  this run's frequency table

- spec:

  this run's population specification

- baseline:

  the list from
  [`read_spec_baseline()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_spec_baseline.md)

- transform:

  this run's transform name

- z_qualify:

  robust z above which a marker is qualified

- z_fail:

  robust z above which a marker fails

- transforms:

  this run's per-panel transforms from
  [`make_transform()`](https://bhagesh-h.github.io/cyRAVEN/reference/make_transform.md),
  or NULL to compare on the analysis scale only when it is unchanged.

## Value

list(markers, populations, spec_changes, summary)

## Details

The cuts are compared in instrument units on the baseline's scale. The
analysis scale is derived from each run's data, so the same cut can have
a different value in another run: the arcsinh cofactor of the same 30
files was 261 in one version and 403 in another. Each median cut is
therefore carried back to instrument units with this run's transform and
forward with the baseline's. Where a transform cannot be rebuilt the
result is "not comparable".

## Examples

``` r
set.seed(1)
x <- example_cohort()
file <- tempfile(fileext = ".json")
write_spec_baseline(file, x$thresholds, x$freq, x$spec)
# a second cohort, tested against the first
new <- example_cohort()
r <- specification_conformance(
    new$thresholds,
    new$freq,
    new$spec,
    read_spec_baseline(file)
)
r$summary
#> $n_fail
#> [1] 0
#> 
#> $n_qualify
#> [1] 0
#> 
#> $n_method_changed
#> [1] 0
#> 
#> $transform_changed
#> [1] FALSE
#> 
#> $spec_changed
#> [1] FALSE
#> 
#> $baseline_created
#> [1] "2026-12-25T12:22:22+0000"
#> 
```
