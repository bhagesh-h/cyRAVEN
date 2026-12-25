# Compare every sample with its manual gates

Compare every sample with its manual gates

## Usage

``` r
manual_membership_tables(manual, reads, gates, pops, map_path = NULL)
```

## Arguments

- manual:

  result of
  [`read_manual_membership()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_manual_membership.md).

- reads, gates, pops:

  the run's reads, gate results and scored populations.

- map_path:

  the `--manual-map` CSV, or NULL.

## Value

list(events, missing): the comparison with `sample_id`, or NULL, and the
membership files that matched no sample.
