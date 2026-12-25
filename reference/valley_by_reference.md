# Choose between the lowest and the deepest density minimum

A marker with a negative, an intermediate and a bright mode has two
minima, and the intermediate cells may belong to either side. On an open
mass cytometry data set of whole blood, CD66 had three modes in one
donor: the intermediate cells (asinh 1 to 2.3) were half CD3+ T cells
with low CD11b, so they were negatives with a raised background and the
upper minimum was right; the lower one called 45% of the cells
granulocytes instead of 35%. The data decide: cells positive for a
marker that the configuration excludes from every population positive
for `m` (see
[`negative_reference_cells()`](https://bhagesh-h.github.io/cyRAVEN/reference/negative_reference_cells.md))
are negative for `m`. If they lie above the lower minimum at least as
often as the other cells do, that minimum is inside the negative
population and the deepest one is taken. Without enough reference cells
the deepest minimum is kept, as for any cut.

## Usage

``` r
valley_by_reference(m, x, thr, spec, low, deep, min_events = 500L)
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

- low, deep:

  the lowest and the deepest density minimum.

- min_events:

  fewest events among the reference cells and among the others. Default
  500.

## Value

list(choice ("lowest" or "deepest"), threshold, n_reference,
ref_above_low, other_above_low, ref_above_deep, other_above_deep, from);
the shares are NA without a reference.
