# One sample's file as a flowFrame ready to be subset and written

Integer channels stored on a log scale (`$PnE`) are written linear: the
subset is written as floating point, for which FCS 3.1 allows no log
amplification.

## Usage

``` r
filtered_source_frame(
  path,
  values = "stored",
  external = NULL,
  cap = FALSE,
  used = NULL,
  platform = "fluorescence"
)
```

## Arguments

- path:

  the original FCS file

- values:

  "stored" or "compensated"

- external:

  matrix from `--spillover`, or NULL

- cap:

  whether the run capped saturated events instead of removing them; a
  compensated export then starts from the capped values, as the run did

- used:

  channels the cap applies to, in `alter.names` spelling

- platform:

  `"fluorescence"` or `"mass"`, as the file was read.

## Value

list(ff, linearised, compensation): the frame, the number of channels
converted and the compensation status of its values
