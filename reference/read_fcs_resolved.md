# Read one FCS file and resolve marker symbols

Channel names depend on the instrument, and `alter.names = TRUE` changes
them (`[[RB613]]-A` becomes `X..RB613...A`), so the marker names are
taken from `$PnS`. In "CD45 : SparkUV-387 - Area" the marker is the text
before " : ".

## Usage

``` r
read_fcs_resolved(
  path,
  sample_id = NULL,
  max_events = 0L,
  ignore_channels = NULL,
  keep_af = character(0),
  margins = c("remove", "cap"),
  platform = c("fluorescence", "mass"),
  scatter_saturated_keep = TRUE
)
```

## Arguments

- path:

  File path.

- sample_id:

  The sample id.

- max_events:

  The max events. Default `0L`.

- ignore_channels:

  Character vector of marker names to drop before the panel fingerprint
  is taken, or NULL. Names match whole and case-insensitively; a name
  containing `*` is treated as a glob.

- keep_af:

  autofluorescence channels the configuration names. These stay markers;
  every other one is set aside, see
  [`is_autofluorescence_channel()`](https://bhagesh-h.github.io/cyRAVEN/reference/is_autofluorescence_channel.md).

- margins:

  `"remove"` (default) drops every saturated event of a marker or
  scatter channel
  ([`margin_events()`](https://bhagesh-h.github.io/cyRAVEN/reference/margin_events.md));
  `"cap"` keeps every event and sets each value above the declared range
  to it instead, which is what earlier versions did.

- platform:

  `"fluorescence"`, or `"mass"` for mass cytometry: markers are then the
  isotope channels with a target
  ([`resolve_mass_channels()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_mass_channels.md)),
  no event counts as saturated, and `technical` names the DNA, bead,
  event-length and Gaussian-parameter columns.

- scatter_saturated_keep:

  keep events saturated in scatter alone (default TRUE); FALSE removes
  them with the rest, as before.

## Value

list(exprs, marker_cols, scatter_cols, af_cols, channel_names, descs,
keywords, channel_range, margin, n_events, n_events_file, subsampled,
file, sample_id, scatter_saturated: NULL or list(fsc, ssc) of logical
per kept event, saturated in a forward or side scatter channel)

## Details

Files larger than 99,999,999 bytes store their data offsets in the
keywords \$BEGINDATA and \$ENDDATA; flowCore reads them.

Log-amplified channels, declared in `$PnE`, are converted to a linear
scale first, as flowCore does; see
[`linearise_channels()`](https://bhagesh-h.github.io/cyRAVEN/reference/linearise_channels.md).

Saturated events have no true value in the saturated channel and are
removed, as in flowAI and PeacoQC's `RemoveMargins()`. Values that
continue above a declared range that is too low are kept; see
[`margin_events()`](https://bhagesh-h.github.io/cyRAVEN/reference/margin_events.md).
`margins = "cap"` keeps saturated events at the limit of the channel.

## Examples

``` r
set.seed(1)
paths <- simulate_cohort(tempfile("cohort"), n_donors = 2, n_cells = 500)
rd <- read_fcs_resolved(list.files(paths$fcs, full.names = TRUE)[1])
rd$marker_cols
#> Viability      CD45       CD3       CD4       CD8      CD19      CD14      CD38 
#>         4         5         6         7         8         9        10        11 
rd$n_events
#> [1] 500
```
