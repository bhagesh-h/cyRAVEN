# Size above which a table is named rather than embedded

Set with `options(cyRAVEN.report_table_max_mb = )`. The default of 8 MB
is larger than every summary table of a run and smaller than the exports
with one row per cell.

## Usage

``` r
report_table_max_bytes()
```

## Value

the limit in bytes, one number.
