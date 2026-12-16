# Cells per AutoSpectral autofluorescence spectrum

Cells per AutoSpectral autofluorescence spectrum

## Usage

``` r
autofluorescence_index(reads, gates, pops)
```

## Arguments

- reads, gates, pops:

  see
  [`autofluorescence_levels()`](https://bhagesh-h.github.io/cyRAVEN/reference/autofluorescence_levels.md)

## Value

data.frame: `sample_id`, `population`, `af_index`, `n_cells`,
`pct_of_population`; or NULL when no file has an index channel
