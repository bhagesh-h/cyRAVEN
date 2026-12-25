# Events of the main scatter population

The region around the highest point of the FSC-A / SSC-A density where
the density is above a third of that maximum, as in AutoSpill's gate.
The outer 1% of each axis is left out of the density and of the region.

## Usage

``` r
main_scatter_events(fsc, ssc, n = 100L, share = 0.33)
```

## Arguments

- fsc, ssc:

  linear scatter values.

- n:

  grid points per axis. Default 100L.

- share:

  the density level, as a share of the maximum. Default 0.33.

## Value

logical vector; all FALSE when no density can be computed.
