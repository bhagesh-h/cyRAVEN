# Write one subset of a file

Write one subset of a file

## Usage

``` r
write_filtered_fcs(ff, rows, path, keywords = list())
```

## Arguments

- ff:

  flowFrame from
  [`filtered_source_frame()`](https://bhagesh-h.github.io/cyRAVEN/reference/filtered_source_frame.md)

- rows:

  rows of the original file to keep

- path:

  destination

- keywords:

  named list of keywords to add

## Value

`path`, invisibly
