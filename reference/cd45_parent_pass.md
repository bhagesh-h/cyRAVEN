# Events in a sample's CD45+ parent, at a given CD45 cut

`cd45_x > threshold`, OR-ed with the granulocyte condition the gate
added in mass data (`g$cd45_or`, see
[`cd45_or_marker()`](https://bhagesh-h.github.io/cyRAVEN/reference/cd45_or_marker.md)).
Every place that rebuilds the parent goes through this, so the parent is
the one the run counted.

## Usage

``` r
cd45_parent_pass(cd45_x, threshold, or = NULL)
```

## Arguments

- cd45_x:

  transformed CD45 values of every event.

- threshold:

  the CD45 cut (on the same scale).

- or:

  `g$cd45_or`: NULL, or list(marker, threshold, mask).

## Value

a logical vector over the events.
