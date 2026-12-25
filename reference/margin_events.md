# Find the saturated events at the top of a channel's range

An event is saturated (a margin event) when, in any of the channels
`used`, it is at or above the highest value of the channel (`margin_at`
from
[`linearise_channels()`](https://bhagesh-h.github.io/cyRAVEN/reference/linearise_channels.md))
and one of these holds:

## Usage

``` r
margin_events(
  ex,
  scale,
  used,
  warn_frac = 0.01,
  pile_min = 10L,
  pile_frac = 1e-04,
  stray_gap = 10,
  cont_frac = 0.25,
  label = "",
  scatter = integer(0),
  scatter_warn_frac = 0.1
)
```

## Arguments

- ex:

  Expression matrix, linear units.

- scale:

  The `scale` table from
  [`linearise_channels()`](https://bhagesh-h.github.io/cyRAVEN/reference/linearise_channels.md).

- used:

  Column indices judged: the marker and scatter channels.

- warn_frac:

  Warn when more than this fraction of events is removed, or is above a
  channel's declared range and kept. Default `0.01`.

- pile_min, pile_frac:

  The smallest pile of identical values read as saturation:
  `max(pile_min, ceiling(pile_frac * nrow(ex)))` events. Defaults `10`
  and `1e-4`.

- stray_gap:

  A value above the top this many times the next value below it is a
  stray. Default `10`.

- cont_frac:

  The values above the top continue the data unless the band from half
  the top to the top holds less than this fraction of each neighbouring
  octave. Default `0.25`.

- label:

  File name for the log line.

- scatter:

  Column indices of the scatter channels among `used`. An event
  saturated in scatter alone is a large or granular cell whose
  fluorescence is on scale: it is reported in `scatter_only` and the
  caller may keep it (see
  [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md)).

- scatter_warn_frac:

  Warn about events saturated in scatter only when they are more than
  this fraction of the file. Default `0.10`. They are kept, so a few
  percent (granular cells at the top of SSC) is only logged: on the open
  data it was at most 6.8% of a file in 64 files of three sets (one
  WARNING per single-stain control before), against 28-50% in the lung
  and brain digests of a fourth, where the scatter voltages were set too
  high for the cells.

## Value

list(event = logical per event saturated in any judged channel, n =
count, by_channel = named integer count per judged channel with any,
fluorescence = logical per event saturated in a channel other than
scatter, scatter_only = logical per event saturated in scatter alone,
scatter_by = named list of logical per scatter channel with any, above =
named integer count kept above the declared range per channel with any,
n_above = events kept above the declared range of at least one channel)

## Details

- the data are integers (`$DATATYPE I`, or a linearised log channel),
  which cannot hold a value above the highest channel number;

- it belongs to a pile of identical values at or above the top: at least
  `pile_min` events, or `pile_frac` of the file if more, with one value,
  as a clipping digitiser writes;

- it lies more than `stray_gap` times above the next lower value in the
  channel, an isolated value that is not a measurement;

- the data of the channel do not reach the top: the band from half the
  top to the top holds fewer than `pile_min` events, or fewer than
  `cont_frac` times the events of both neighbouring octaves (a quarter
  to half the top, and the top to twice it). Values above the top then
  do not continue the data below it. An instrument that writes the area
  of a clipped pulse does this.

Other values above the top of a floating-point channel are kept. They
continue from dense data just below the top, so the channel measured
them and the declared range (`$PnR`) is too low. They are counted per
channel in `above`, and a warning names a channel with more than
`warn_frac` of its events there.

Saturated events are removed because their true value is unknown. flowAI
(Monaco et al. 2016) and PeacoQC's `RemoveMargins()` (Emmaneel et al.
2022) do the same, and judge against the declared range. A header that
declares too low a range then removes cells: in one spectral file with a
declared SSC-A range of 16,384, 8.8% of the events lay above it, up to
469,932, and were the largest cells of the file.
