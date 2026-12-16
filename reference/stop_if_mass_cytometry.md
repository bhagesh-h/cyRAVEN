# Stop when mass cytometry files are read as fluorescence

A CyTOF file has no scatter and carries ion counts and calibration
beads, so the fluorescence path would run on it far enough to produce
numbers before failing at the scatter gate. See
[`is_mass_cytometry()`](https://bhagesh-h.github.io/cyRAVEN/reference/is_mass_cytometry.md)
for how it is recognised.

## Usage

``` r
stop_if_mass_cytometry(nm, desc, kw, label = "")
```

## Arguments

- nm, desc:

  `$PnN` and `$PnS` values.

- kw:

  keyword list.

- label:

  file name for the message.

## Value

`invisible(FALSE)`, or an error.
