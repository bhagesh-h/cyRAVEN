# One channel name for a marker whose files spell it differently

Names that differ only in punctuation (`[[RB613]]-A` and `RB613-A`) are
one channel, and the shortest spelling stands for all. Otherwise the
marker was measured with different dyes or detectors, and its own name
is used.

## Usage

``` r
common_channel(ch, marker)
```

## Arguments

- ch:

  channel names of one marker over the files

- marker:

  the marker

## Value

character; attribute `mixed` TRUE when the channels really differ
