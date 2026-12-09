# Stratified rank-sum statistic (van Elteren)

Stratified rank-sum statistic (van Elteren)

## Usage

``` r
van_elteren_stat(y, is_g, stratum)
```

## Arguments

- y:

  values

- is_g:

  logical, TRUE for the tested group

- stratum:

  stratum label per value

## Value

the weighted sum over strata of (rank sum of the group - its
expectation)
