# Read the multiplier out of a count column's own header text

"PBMC count x 10^6" and "PBMC count" differ by a factor of a million.
The multiplier is read from the header. Without one the values are taken
as they are, and a message names the header so that it can be checked.

## Usage

``` r
total_counts_scale(txt)
```

## Arguments

- txt:

  Header text of the count column.

## Value

list(scale, label)
