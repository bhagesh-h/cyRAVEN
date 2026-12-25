# Learn one monotone map per batch and marker from the anchors

Learn one monotone map per batch and marker from the anchors

## Usage

``` r
fit_anchor_maps(values, batch, markers, min_cells = 200L)
```

## Arguments

- values:

  list of anchor matrices, cells x markers, transformed, one per anchor
  sample.

- batch:

  batch of each.

- markers:

  markers to map.

- min_cells:

  an anchor with fewer cells is not used.

## Value

list(maps, batches): `maps[[batch]][[marker]]` holds `from` and `to`.
Each anchor counts equally within its batch, and each batch in the goal.
