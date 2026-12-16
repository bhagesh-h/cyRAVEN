# Megabytes the requested filtered files will take

Four bytes per event and channel, the size FCS floating-point data have.

## Usage

``` r
filtered_fcs_size(reads, gates, pops, steps, acquisition = FALSE)
```

## Arguments

- reads:

  per-sample reads

- gates:

  per-sample gate objects

- pops:

  per-sample scoring results

- steps:

  result of
  [`parse_filter_steps()`](https://bhagesh-h.github.io/cyRAVEN/reference/parse_filter_steps.md)

- acquisition:

  whether unstable or PeacoQC-flagged events were removed

## Value

number of megabytes
