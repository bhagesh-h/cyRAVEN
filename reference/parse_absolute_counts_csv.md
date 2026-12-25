# Parse the normalized CSV into long format: sample_raw, population, cells_per_ul

A column holds counts when it has header text and at least one number
below it. A column with header text and no numbers (for example "in 1 mL
blood") is read as the unit, and counts per mL are converted to cells
per microlitre. Without a unit the values are taken as cells per
microlitre, with a message in the log.

## Usage

``` r
parse_absolute_counts_csv(csv_path)
```

## Arguments

- csv_path:

  The csv path.

## Value

a data.frame with `sample_raw`, `population` and `cells_per_ul`.
