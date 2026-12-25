# The tissue of each sample, from the sample sheet

The tissue of each sample, from the sample sheet

## Usage

``` r
sample_tissues(smap, column = "tissue")
```

## Arguments

- smap:

  sample sheet, or NULL.

- column:

  name of the tissue column.

## Value

named character vector (sample_id -\> tissue) over the samples that have
one, or NULL where the column is missing or empty.
