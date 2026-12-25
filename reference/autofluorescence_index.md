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

## Examples

``` r
set.seed(1)
x <- example_cohort()
# AutoSpectral writes the number of the spectrum it used for each cell
reads <- lapply(x$reads, function(r) {
    r$af <- cbind("AF Index" = sample(1:3, nrow(r$exprs), TRUE))
    r
})
head(autofluorescence_index(reads, x$gates, x$pops))
#>   sample_id  population af_index n_cells pct_of_population
#> 1       S01       CD45+        1     532             33.42
#> 2       S01       CD45+        2     517             32.47
#> 3       S01       CD45+        3     543             34.11
#> 4       S01 CD4 T cells        1     191             34.17
#> 5       S01 CD4 T cells        2     184             32.92
#> 6       S01 CD4 T cells        3     184             32.92
```
