# How much the beads' signal changed during an acquisition

How much the beads' signal changed during an acquisition

## Usage

``` r
bead_drift(x, bins = 10L)
```

## Arguments

- x:

  140Ce counts of the bead events, in file order.

- bins:

  equal-count bins.

## Value

highest over lowest bin median; NA below 50 beads per bin.
