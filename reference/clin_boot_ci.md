# Percentile bootstrap interval for a rank effect size

In a small cohort the interval shows how little the data restrict the
effect. It is approximate: below about nine observations its coverage is
less than 95%. Below `min_n` no interval is given.

## Usage

``` r
clin_boot_ci(stat, n, B = 2000L, min_n = 6L, seed = 42L)
```

## Arguments

- stat:

  function of an index vector returning the effect.

- n:

  number of observations to resample.

- B:

  resamples.

- min_n:

  fewest observations for an interval to be reported at all.

- seed:

  fixed so the same table always yields the same interval.

## Value

numeric vector of two, the lower and upper end of the 95% interval; both
`NA` when it cannot be estimated.

## Details

The random stream is restored afterwards.
