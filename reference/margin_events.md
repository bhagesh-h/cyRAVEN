# Find the saturated events at the top of a channel's range

WHAT: an event is saturated (a margin event) when, in any of the
channels `used`, it is at or above that channel's highest value
(`margin_at` from
[`linearise_channels()`](https://bhagesh-h.github.io/cyRAVEN/reference/linearise_channels.md))
AND one of these holds:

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
  label = ""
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

  The values above the top continue the data when the band from half the
  top to the top holds at least this fraction of their number. Default
  `0.25`.

- label:

  File name for the log line.

## Value

list(event = logical per event removed, n = count, by_channel = named
integer count removed per judged channel with any, above = named integer
count kept above the declared range per channel with any, n_above =
events kept above the declared range of at least one channel)

## Details

- the data are integers (`$DATATYPE I`, or a linearised log channel),
  which cannot hold a value above the highest channel number, so every
  event there was clipped;

- it is one of a pile of identical values at or above the top: at least
  `pile_min` events, or `pile_frac` of the file if more, sharing one
  value. That pile is what a clipping digitiser writes;

- it lies more than `stray_gap` times above the next value below it in
  the channel: an isolated value far beyond the rest of the data, such
  as the 6.8e8 found under a declared 262,144 on one cohort, which is
  not a measurement at all;

- the channel's data do not reach the top: fewer than `cont_frac` times
  as many events lie in the band from half the top to the top as above
  the top (and fewer than `pile_min`). The values above the top are then
  not the continuation of the data below it. A digital instrument that
  writes the area of a clipped pulse does this: on one conventional
  cohort about 2,000 events per file were above the top in ten or more
  channels at once, at 1.3 to 50 times the top and no two alike, while
  the cells below the top stopped at half of it.

Any other value above the top of a floating-point channel is kept. Those
values carry on from dense data just below the top, which a saturated
detector does not produce: the channel measured them, and the declared
range (`$PnR`) is lower than what the instrument recorded. They are
counted per channel in `above`, and a channel with more than `warn_frac`
of its events there is named in a warning about the file's header.

WHY SATURATED EVENTS ARE REMOVED RATHER THAN KEPT. A saturated event has
no true value in the saturated channel: it is somewhere above the top,
by an unknown amount. flowAI removes "margin events in the upper limit
of the dynamic range" (Monaco et al. 2016) and PeacoQC's
`RemoveMargins()` does the same (Emmaneel et al. 2022). Capping them
instead, which flowCore's `read.FCS()` and earlier versions of this
package did, keeps the event and invents a value for it.

WHY NOT EVERY VALUE ABOVE `$PnR`. Both tools judge against the declared
range, so a header that declares too little removes cells. On a 30-file
spectral cohort, files from one instrument declared SSC-A ranges from
16,384 to 524,288; in the file declaring 16,384, 8.8% of events lay
above it, up to 469,932, with no more than three events sharing any
value. Those were the file's largest cells, and removing them moved its
scatter gate. Across the 30 files no used channel had a pile at its top
(at most eight events sharing a value); the rule removes 0.001% to 0.01%
of each file and keeps the rest. On the conventional cohort it removes
0.07% to 1.3% of each file, as the rule by `$PnR` alone did, and keeps
at most 0.2%.
