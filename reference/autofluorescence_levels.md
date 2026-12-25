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

## Examples

``` r
set.seed(1)
x <- example_cohort()
# a spectral file has its autofluorescence channel in `af`
reads <- lapply(x$reads, function(r) {
    r$af <- cbind("AF color 1" = rnorm(nrow(r$exprs), 500, 100))
    r
})
head(autofluorescence_levels(reads, x$gates, x$pops))
#>   sample_id    channel  population n_cells median_af p95_af
#> 1       S01 AF color 1       CD45+    1592    497.34 654.35
#> 2       S01 AF color 1 CD4 T cells     559    502.17 658.82
#> 3       S01 AF color 1 CD8 T cells     277    488.21 648.89
#> 4       S01 AF color 1     B cells     224    503.28 663.48
#> 5       S01 AF color 1   Monocytes     383    498.05 651.23
#> 6       S02 AF color 1       CD45+    1632    498.67 671.66
```
