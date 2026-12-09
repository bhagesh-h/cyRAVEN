# Which samples were acquired on which day, and what that does to the design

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
