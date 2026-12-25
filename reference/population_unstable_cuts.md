# Defining cuts the resampling barely found

Defining cuts the resampling barely found

## Usage

``` r
population_unstable_cuts(freq, spec, ut, min_rate = 0.8)
```

## Arguments

- freq:

  frequency table with `sample_id`, `population`.

- spec:

  resolved specification (attribute `cut_scope`).

- ut:

  `threshold_uncertainty.csv` rows: `sample_id`, `marker`,
  `bootstrap_valley_rate`; or NULL.

- min_rate:

  below this share of resamples the cut is unstable. Default 0.8.

## Value

character per row: "marker (found in 55% of resamples)" joined with ";
", or "".
