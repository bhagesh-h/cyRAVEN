# Match each –absolute-counts row to this run's sample_id

Tries the patient_id first, then the file name. Case, spaces, the
extension and a trailing " copy" are ignored. Rows that match neither
are dropped and named in the log.

## Usage

``` r
match_absolute_counts_samples(ac, smap)
```

## Arguments

- ac:

  The ac.

- smap:

  Sample map joining sample_id to patient_id.

## Value

`ac` with its `sample_id` column filled in, without the rows that
matched no sample.
