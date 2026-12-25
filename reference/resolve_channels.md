# Decide which channels are markers and which are scatter

One channel per detector is used: the area, or the height where the
detector records no area. Width is not used. With both area and height,
a marker would count twice in the embedding.

## Usage

``` r
resolve_channels(nm, desc, features = NULL)
```

## Arguments

- nm:

  `$PnN` values, as read.

- desc:

  `$PnS` values.

- features:

  `$PnFEATURE` values, or NULL.

## Value

list(markers = named integer, marker symbol -\> column; scatter = named
integer keyed `FSC-A`, `FSC-H`, `SSC-A`, `SSC-H`; height_markers =
markers taken from pulse height; height_only = TRUE when every marker
was)

## Details

The choice is made for each detector, because a file can hold area for
one detector and height for the others. FCS 3.2 records the feature for
each parameter in `$PnFEATURE` (Spidlen et al. 2021).
