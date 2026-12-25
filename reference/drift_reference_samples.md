# Which samples describe drift: the reference group, at its first visit

Which samples describe drift: the reference group, at its first visit

## Usage

``` r
drift_reference_samples(
  ids,
  group_of = NULL,
  reference = NULL,
  timepoint_of = NULL,
  group_is_timepoint = FALSE
)
```

## Arguments

- ids:

  candidate sample ids (non-control, QC-passing)

- group_of:

  named vector, sample id to group, or NULL

- reference:

  reference group, or NULL

- timepoint_of:

  named vector, sample id to timepoint, or NULL

- group_is_timepoint:

  TRUE when the group column is the timepoint

## Value

list(ids, rule), or list(ids = character(0), rule = reason)
