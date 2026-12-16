# Group differences restricted to acquisition days that hold both groups

For each group against the reference and each population: the van
Elteren test over the days holding both, the median of within-day
differences (group minus reference), the median of all differences
without stratification for comparison, and the smallest p the days'
arrangements can give at all (with three days of one control each,
0.125). BH across populations within a comparison. A group sharing no
day with the reference gets one row saying so.

## Usage

``` r
stats_shared_day_sensitivity(
  freq,
  day_of,
  group_of,
  reference,
  n_perm = 9999L,
  max_exact = 20000L,
  seed = 42L
)
```

## Arguments

- freq:

  population frequency table

- day_of:

  named vector, sample id to acquisition day

- group_of:

  named vector, sample id to group

- reference:

  reference group

- n_perm, max_exact:

  see
  [`van_elteren_test()`](https://bhagesh-h.github.io/cyRAVEN/reference/van_elteren_test.md)

- seed:

  RNG seed; the global stream is restored on exit

## Value

data frame, or NULL when there is nothing to compare
