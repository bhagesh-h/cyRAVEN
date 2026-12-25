# Share of reference cells among the events above each cut

The reference cells are those the configuration excludes from every
population positive for `m`
([`negative_reference_cells()`](https://bhagesh-h.github.io/cyRAVEN/reference/negative_reference_cells.md)).
A cut that separates the marker's own positives leaves few of them above
it; a cut between the negatives and a bright population of excluded
cells leaves mostly them. On an open whole-blood mass cytometry file a
weak bright CD16 mode at asinh 4-5 was CD66+ neutrophils; the minimum
below it (3.86) left 0.02% CD16+ NK cells where the other files had
about 1%.

## Usage

``` r
reference_share_above(m, x, thr, spec, cuts, min_events = 500L)
```

## Arguments

- m:

  the marker.

- x:

  matrix of the parent's events, on the analysis scale.

- thr:

  named cuts of this sample.

- spec:

  resolved specification.

- cuts:

  numeric vector of cuts.

- min_events:

  fewest reference events. Default 500.

## Value

numeric vector, one share per cut (NA where no event is above), or NULL
without a reference.
