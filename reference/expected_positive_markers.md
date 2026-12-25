# Markers that the definition of a population requires to be positive

Feeds the heatmap's gate-audit outline. Reads the same `populations:`
spec the scoring uses, so the audit cannot drift from the definitions it
audits. `any_of` members are included: any one of them being bright
satisfies the gate, so all are legitimate places to look.

## Usage

``` r
expected_positive_markers(spec)
```

## Arguments

- spec:

  Population specification mapping population name to marker directions.
  See
  [`default_population_spec()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_population_spec.md).

## Value

a named list with one character vector per population: the markers it is
required to be positive for. Populations without one are left out;
`NULL` for an empty `spec`.

## Examples

``` r
set.seed(1)
x <- example_cohort()
expected_positive_markers(x$spec)
#> $`CD4 T cells`
#> [1] "CD3" "CD4"
#> 
#> $`CD8 T cells`
#> [1] "CD3" "CD8"
#> 
#> $`B cells`
#> [1] "CD19"
#> 
#> $Monocytes
#> [1] "CD14"
#> 
```
