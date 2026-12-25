# The relative measurement error of each sample's WBC count

Read from a `wbc_cv` column of the patient table, joined to samples on
patient as `wbc_per_ul` is. Values of 1 or more are read as percentages.

## Usage

``` r
sample_wbc_cv(patients, smap)
```

## Arguments

- patients:

  the patient table, or NULL.

- smap:

  the sample map, or NULL.

## Value

named numeric (sample id -\> relative CV), possibly empty.
