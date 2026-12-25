# Canonical text form of a population specification

Used to detect that the specification itself changed between runs, which
makes a threshold comparison meaningless: a population defined
differently is a different population, however similar its frequency.

## Usage

``` r
spec_fingerprint(spec)
```

## Arguments

- spec:

  population specification

## Value

named character vector, one canonical string per population

## Details

The full text is stored rather than a hash, so a mismatch can name the
population that changed instead of only asserting that something did.

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 2)
spec_fingerprint(x$spec)
#>                         B cells                     CD4 T cells 
#>          "CD19=above,CD3=below" "CD3=above,CD4=above,CD8=below" 
#>                     CD8 T cells                       Monocytes 
#> "CD3=above,CD4=below,CD8=above"          "CD14=above,CD3=below" 
```
