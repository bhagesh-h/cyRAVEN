# What the mass cytometry cleanup did to each file

What the mass cytometry cleanup did to each file

## Usage

``` r
mass_event_tables(reads, gates)
```

## Arguments

- reads, gates:

  named lists of reads and
  [`apply_gate_hierarchy()`](https://bhagesh-h.github.io/cyRAVEN/reference/apply_gate_hierarchy.md)
  results.

## Value

list(samples, cuts): `samples` is `mass_events.csv`, `cuts` is
`mass_cuts.csv`, one row per sample and cut.
