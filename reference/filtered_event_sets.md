# The original-file rows left after each step of one sample

The original-file rows left after each step of one sample

## Usage

``` r
filtered_event_sets(rd, gate, scored = NULL, acquisition = FALSE)
```

## Arguments

- rd:

  the sample's read, with `file_event` and `file_event_margins`

- gate:

  its gate object from
  [`apply_gate_hierarchy()`](https://bhagesh-h.github.io/cyRAVEN/reference/apply_gate_hierarchy.md)

- scored:

  its scoring result, with a mask per population

- acquisition:

  whether unstable or PeacoQC-flagged events were removed

## Value

list(steps, populations), each a named list of integer rows of the
original file in file order
