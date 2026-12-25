# Read a conformance baseline

Read a conformance baseline

## Usage

``` r
read_spec_baseline(path)
```

## Arguments

- path:

  path written by
  [`write_spec_baseline()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_spec_baseline.md)

## Value

the baseline list

## Examples

``` r
set.seed(1)
x <- example_cohort()
file <- tempfile(fileext = ".json")
write_spec_baseline(file, x$thresholds, x$freq, x$spec)
names(read_spec_baseline(file))
#> [1] "format"          "created"         "cyraven_version" "transform"      
#> [5] "cofactors"       "transforms"      "spec"            "markers"        
#> [9] "populations"    
```
