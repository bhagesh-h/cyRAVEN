# List the acquisition parameters and the names the run resolves them to

One row per parameter: index, the detector name (`$PnN`), the
description (`$PnS`), the symbol the run resolves it to, and how the run
will use it. The resolved symbol is the string a population
specification has to name.

## Usage

``` r
list_channels(
  fcs,
  ignore = NULL,
  optional = NULL,
  platform = "fluorescence",
  keep = character(0)
)
```

## Arguments

- fcs:

  Paths to the FCS files.

- ignore:

  Patterns as given to `--ignore-channels` (see
  [`ignore_channel_match()`](https://bhagesh-h.github.io/cyRAVEN/reference/ignore_channel_match.md)),
  or NULL.

- optional:

  Marker names as given to `--panel-optional-markers`, or NULL.

- platform:

  `"fluorescence"` or `"mass"`.

- keep:

  Channels to keep without a target, see
  [`resolve_mass_channels()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_mass_channels.md).

## Value

invisible data.frame of the reference file's parameters.

## Details

Reads headers only, so it costs nothing on large files, and reads every
file rather than the first so a panel that differs between files is
reported.

With `ignore` and `optional`, the files are compared as the run will
compare them: channels matched by `--ignore-channels` are dropped before
the panel fingerprint, and markers named by `--panel-optional-markers`
do not enter it. The split without them is reported beside, so a
suggested fix can be confirmed before a run.
