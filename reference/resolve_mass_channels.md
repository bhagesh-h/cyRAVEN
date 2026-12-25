# Which channels of a mass cytometry file are markers, and which are technical

Markers are isotope channels whose label names a target. Background and
empty channels, the bead and DNA metals, barcodes (`BC1`, `Barcode_1`)
and columns that are no measurement (time, file number) are left out. In
a file without isotope names every column that is not technical is a
marker.

## Usage

``` r
resolve_mass_channels(nm, desc, keep = character(0), ignore = character(0))
```

## Arguments

- nm, desc:

  `$PnN` and `$PnS` values.

- keep:

  names to keep although the panel gives them no target, written as
  isotope (`Pt195`), channel or label: the viability metal, most often.

- ignore:

  names of channels that are no markers here, see
  [`ignore_channel_match()`](https://bhagesh-h.github.io/cyRAVEN/reference/ignore_channel_match.md).
  Applied before two metals of one antigen are told apart, so ignoring
  one of them leaves the other its plain name.

## Value

list(markers = named integer, technical = named integer with any of
`dna`, `bead`, `event_length`, `center`, `offset`, `width`, `residual`,
`time`; unused = names of isotope channels left out).
