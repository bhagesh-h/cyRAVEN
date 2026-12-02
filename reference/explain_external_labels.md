# Learn and validate a gate for each externally supplied label

Only cells that carry a label are used. A cell without one was not seen
by the other tool (it drew its own subsample), so its type is unknown,
not "another label": counting those cells as negatives made every gate
look imprecise. On a sepsis comparison where 5.3% of embedded cells
carried a cyCONDOR label, every held-out F1 came out between 0.02 and
0.11 for that reason. To score cells the other tool removed as
negatives, give them a label of their own in the label file (for example
`removed`).

## Usage

``` r
explain_external_labels(
  cells,
  features,
  min_cells = 200L,
  max_labels = 6L,
  donor_col = "sample_id",
  max_donors = 8L,
  transfer_max_cells = 20000L,
  seed = 42L,
  ...
)
```

## Arguments

- cells:

  embedding cell table carrying `external_label`

- features:

  marker columns to gate on

- min_cells:

  smallest label worth gating

- max_labels:

  ceiling on how many labels to process

- donor_col:

  column holding the donor identity for the transferability split

- max_donors, transfer_max_cells:

  caps passed to
  [`gate_transferability()`](https://bhagesh-h.github.io/cyRAVEN/reference/gate_transferability.md)

- seed:

  seed for the local RNG stream

- ...:

  passed to
  [`explain_cluster()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_cluster.md)

## Value

list(summary, polygons, transfer, transfer_summary, strategies), or NULL
