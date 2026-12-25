# The package logo as a data URI, or NA when it cannot be found

An installed package keeps `man/figures/` at `help/figures/`, and a
source tree loaded with pkgload keeps the original path; both are tried.
Without the logo the report is still written.

## Usage

``` r
report_logo_uri()
```

## Value

the data URI as one string, or `NA`.
