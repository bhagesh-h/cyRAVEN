# Samples per acquisition day, and the overlap of days and groups

One row per acquisition date: samples and controls acquired that day,
the samples of each group and timepoint, and the declared batch levels
present. The checks name the facts the table implies:

## Usage

``` r
acquisition_design(
  date_raw,
  is_control = NULL,
  group_of = NULL,
  timepoint_of = NULL,
  batch_of = NULL,
  batch_name = "batch",
  reference = NULL
)
```

## Arguments

- date_raw:

  Named character vector, sample id to raw `$DATE`; controls included.

- is_control:

  Named logical vector, sample id to control status.

- group_of:

  Named vector, sample id to study group, or NULL.

- timepoint_of:

  Named vector, sample id to timepoint, or NULL.

- batch_of:

  Named vector, sample id to the declared batch, or NULL.

- batch_name:

  Name of the declared batch column, for the statements.

- reference:

  Reference group, or NULL.

## Value

list(table, checks), or NULL when no file carries a date.

## Details

- `shared_dates`: for each group against the reference group (every pair
  when there is none), the number of dates holding both. Zero means a
  difference between the two cannot be separated from acquisition date
  by any method.

- `outside_reference_dates`: a group whose every sample was acquired
  before the reference group's first sample or after its last, so drift
  seen in the reference group cannot be carried over to it.

- `declared_batch_spans_dates`: the declared batch column has a level
  acquired on more than one date.

- `control_date_distance`: days from each sample to the nearest control
  acquisition.

- `dates_unparsed`: `$DATE` values that could not be read as dates; they
  are kept as labels and left out of the date-ordered checks.

## Examples

``` r
set.seed(1)
x <- example_cohort()
dates <- vapply(x$reads, function(r) r$keywords[["$DATE"]], "")
d <- acquisition_design(dates, group_of = x$group_of)
d$table
#>   acquisition_date    fcs_date n_samples n_controls group_control group_patient
#> 1       2024-01-01 01-JAN-2024         4          0             2             2
#> 2       2024-01-08 08-JAN-2024         4          0             2             2
d$checks
#>          check            subject value
#> 1 shared_dates control vs patient     2
#>                                              statement
#> 1 control and patient share 2 of 2 acquisition date(s)
```
