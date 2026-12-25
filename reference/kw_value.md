# One `$Pn*` keyword, or "" when the file does not carry it

read.FCSHeader returns a named character vector, and `[[` stops with an
error for a name that is absent, so the name is checked first. A
parameter without `$PnS` is common, for example a time channel.

## Usage

``` r
kw_value(kw, i, suffix)
```

## Arguments

- kw:

  Keyword vector from
  [`flowCore::read.FCSheader()`](https://rdrr.io/pkg/flowCore/man/read.FCSheader.html).

- i:

  Parameter index.

- suffix:

  "N" or "S".

## Value

Trimmed character scalar, "" when absent or NA.
