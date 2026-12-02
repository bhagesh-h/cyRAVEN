# Detector settings of every file, per channel the analysis uses

Detector settings of every file, per channel the analysis uses

## Usage

``` r
detector_settings(reads, controls = character(0))
```

## Arguments

- reads:

  named list of
  [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md)
  results.

- controls:

  sample ids of declared control tubes.

## Value

list(table, notes): `table` one row per sample and channel with
`voltage`, `gain`, `cytometer`, `serial`, `is_control`; `notes` the
messages to log.
