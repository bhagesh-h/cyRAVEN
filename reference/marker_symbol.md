# The marker name cyRAVEN resolves from an FCS description

Spectral instruments write `$PnS` as `"CD45 : SparkUV-387 - Area"`:
antibody, detector and pulse statistic. The population definitions use
the antibody, so everything from `" : "` onward is removed. Where `$PnS`
is empty the channel name `$PnN` is used.

## Usage

``` r
marker_symbol(desc, nm = NULL)
```

## Arguments

- desc:

  `$PnS` values.

- nm:

  `$PnN` values, used where `desc` is empty.

## Value

Character vector of resolved marker names.

## Details

A raw file of a Sony ID7000 holds the laser and the detector there
(`"355nm : CH1 - Area"`, `"UV : CH1 - Area"`). That label names no
marker and is the same for every detector of a laser once shortened, so
`$PnN` is used for these too.

[`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md)
and
[`report_input_check()`](https://bhagesh-h.github.io/cyRAVEN/reference/report_input_check.md)
both use this function, so `--check` reports the names that a run uses.
