# The –ignore-channels patterns that drop these autofluorescence channels

Sony writes `$PnN` `[AF color 2]-A` with `$PnS` `AF color 2 - Area`, and
the resolved name is the `$PnS` one, without the bracket. A suggested
`[AF color*` therefore matched nothing on ID7000 files. `*AF color*`
matches both spellings; any other autofluorescence channel is named
exactly.

## Usage

``` r
af_ignore_patterns(af)
```

## Arguments

- af:

  Character vector of channel names, already judged autofluorescence.

## Value

Character vector of patterns, empty when `af` is.
