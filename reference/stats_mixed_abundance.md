# Mixed-effects abundance model for repeated measures

Per population, a binomial GLMM of exclusive-label counts out of the
CD45+ parent with a random intercept per donor, an observation-level
random intercept for overdispersion and, optionally, acquisition day as
a crossed random effect. Tests time, a between-donor group and their
interaction by likelihood ratio. Uses every sample, incomplete donors
included.

## Usage

``` r
stats_mixed_abundance(
  counts,
  donor_of,
  time_of,
  group_of = NULL,
  day_of = NULL,
  reference_time = NULL,
  reference_group = NULL,
  min_cells = 3L,
  min_samples = 6L,
  n_boot = 199L,
  seed = 42L
)
```

## Arguments

- counts:

  output of
  [`exclusive_label_frequencies()`](https://bhagesh-h.github.io/cyRAVEN/reference/exclusive_label_frequencies.md)

- donor_of:

  named vector, sample id to donor

- time_of:

  named vector, sample id to timepoint (the within-donor factor)

- group_of:

  named vector, sample id to a between-donor group, or NULL

- day_of:

  named vector, sample id to acquisition day, or NULL

- reference_time:

  reference level of time, or NULL for the first sorted

- reference_group:

  reference level of group, or NULL

- min_cells, min_samples:

  a population is fitted only when at least `min_samples` samples hold
  `min_cells` cells or more

- n_boot:

  parametric-bootstrap replicates per tested term; 0 keeps the
  chi-squared p only, which is anti-conservative at a dozen donors

- seed:

  RNG seed for the bootstrap; the global stream is restored

## Value

data frame, or NULL
