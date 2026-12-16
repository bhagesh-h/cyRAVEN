# How much of the receiver rises with the source, in cells without the marker

The mean of the receiver in the brightest source cells, over that in
cells without the source, per count of source. Cells above the
receiver's cut are left out unless the slope found so far explains them.

## Usage

``` r
mass_spill_slope(x, y, cut, bright = 200, min_cells = 100L, max_cells = 2000L)
```

## Arguments

- x, y:

  ion counts of source and receiver, the same cells.

- cut:

  the receiver's cut in counts.

- bright, min_cells, max_cells:

  a source cell holds more than `bright` counts; at least `min_cells` of
  them are needed and the brightest `max_cells` are used. Below 200
  counts a share of 0.5% is one ion.

## Value

c(slope, se), NA where it cannot be read.
