# Detector settings of a control that differ from the samples'

Detector settings of a control that differ from the samples'

## Usage

``` r
setting_differences(rd, settings)
```

## Arguments

- rd:

  a read from
  [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md).

- settings:

  data.frame of `detector`, `voltage`, `gain`, one row per detector and
  distinct setting among the samples.

## Value

character vector, one text per differing detector.
