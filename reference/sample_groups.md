# Study group per sample, from the patient table or else the sample map

Study group per sample, from the patient table or else the sample map

## Usage

``` r
sample_groups(patients, smap, gcol = NULL)
```

## Arguments

- patients:

  Patient table, or NULL.

- smap:

  Sample map.

- gcol:

  Group column; NULL means `cohort`, as in the statistics.

## Value

named character vector sample_id -\> group without blanks, or NULL.
