# Fit one population's mixed model and test its terms

Fit one population's mixed model and test its terms

## Usage

``` r
mixed_abundance_one(d, terms, random = "donor", n_boot = 0L)
```

## Arguments

- d:

  data frame with count, n_parent_events, time, donor, and optionally
  group and day

- terms:

  character, the fixed terms to test, in order

- random:

  character, random-effect columns besides `obs`

- n_boot:

  parametric-bootstrap replicates; 0 for the chi-squared p only

## Value

data frame, one row per coefficient and per tested term
