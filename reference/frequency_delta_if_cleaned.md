# Change of each frequency when flagged intervals are excluded

The quantity that turns a QC flag into a decision. A file with a visible
anomaly that moves no population by more than its own gate uncertainty
does not need re-acquiring.

## Usage

``` r
frequency_delta_if_cleaned(tmat, thr, parent, spec, keep, scoped = NULL)
```

## Arguments

- tmat:

  transformed marker matrix for one sample

- thr:

  named threshold vector

- parent:

  logical parent-gate mask

- spec:

  population specification

- keep:

  logical, TRUE for events to retain

- scoped:

  cuts derived within parent populations, or NULL; held fixed.

## Value

data.frame with the reported and cleaned percentage per population

## Examples

``` r
set.seed(1)
x <- example_cohort()
p <- x$pops$S01
keep <- seq_len(nrow(p$tmat)) > 200 # leave out the first 200 events
frequency_delta_if_cleaned(
    p$tmat,
    p$thresholds,
    x$gates$S01$masks$cd45_pos,
    x$spec,
    keep
)
#>    population pct_reported pct_if_cleaned pct_delta_if_cleaned
#> 1 CD4 T cells      35.1131        35.4050               0.2920
#> 2 CD8 T cells      17.3995        17.1089              -0.2906
#> 3     B cells      14.0704        13.9665              -0.1039
#> 4   Monocytes      24.0578        23.9525              -0.1053
```
