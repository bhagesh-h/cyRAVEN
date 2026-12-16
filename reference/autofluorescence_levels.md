# Autofluorescence per sample and population

Autofluorescence per sample and population

## Usage

``` r
autofluorescence_levels(reads, gates, pops, dates = NULL)
```

## Arguments

- reads:

  per-sample reads, with `af`: a matrix of the extracted
  autofluorescence channels, one row per event

- gates, pops:

  per-sample gate objects and scoring results

- dates:

  optional named `Date` vector

## Value

data.frame: `sample_id`, `channel`, `population` ("CD45+" first),
`n_cells`, `median_af`, `p95_af`, and `acquisition_date`; or NULL
