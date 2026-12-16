# Fluorochrome named by each channel

From `$PnN` with the area/height suffix and Sony's brackets removed
(`[[RB613]]-A` -\> `RB613`), else from the part of `$PnS` after a colon
(`CD14 : BUV661 - Area`), matched against the fluorophore database's
name and synonym columns.

## Usage

``` r
channel_fluorochromes(channels, descs = NULL, db)
```

## Arguments

- channels:

  `$PnN` values

- descs:

  `$PnS` values, same length, or NULL

- db:

  the fluorophore database (data.frame with `fluorophore` and `synonym*`
  columns)

## Value

data.frame: channel, candidate, fluorophore (NA when unmatched)
