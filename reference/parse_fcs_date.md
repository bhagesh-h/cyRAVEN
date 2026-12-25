# Parse an FCS `$DATE` value

FCS 3.x writes `dd-mmm-yyyy` (`23-JUN-2026`); FCS 2.0 files often carry
a two-digit year, and some writers use ISO `yyyy-mm-dd`. Month names are
matched against English abbreviations directly, so the result does not
depend on the locale. Anything else, and impossible dates, give `NA`.

## Usage

``` r
parse_fcs_date(x)
```

## Arguments

- x:

  Character vector of `$DATE` values.

## Value

A `Date` vector the length of `x`.
