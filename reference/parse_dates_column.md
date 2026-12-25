# Parse a whole column of dates, resolving day/month order from the column

A date such as "12/11/58" can be read in two ways. The order of day and
month is therefore decided once for the whole column, from a value whose
first number is larger than 12.

## Usage

``` r
parse_dates_column(v, reference_date = Sys.Date(), label = "date")
```

## Arguments

- v:

  character vector of raw date strings.

- reference_date:

  Date used to place two-digit years and to flag values in the future.

- label:

  column name, used in messages.

## Value

Date vector, NA where unparseable.

## Details

Two-digit years are recognised as such. R's `%Y` accepts them without an
error and returns the year 58 instead of 1958.
