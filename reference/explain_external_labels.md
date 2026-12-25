# Learn and validate a gate for each externally supplied label

Only cells that carry a label are used. A cell without one was not seen
by the other tool (it drew its own subsample), so its type is unknown,
not "another label": counting those cells as negatives made every gate
look imprecise. In one comparison where 5.3% of embedded cells carried a
cyCONDOR label, every held-out F1 came out between 0.02 and 0.11 for
that reason. To score cells the other tool removed as negatives, give
them a label of their own in the label file (for example `removed`).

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

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 4, n_cells = 600)
# any labels work, for example clusters from another tool
x$cells$external_label <- ifelse(
    x$cells$population_label == "B cells",
    "cluster 1",
    "rest"
)
e <- explain_external_labels(
    x$cells,
    c("CD3", "CD4", "CD19"),
    max_labels = 1
)
#> [12:18:35]   external labels: 'rest' -> CD19/CD3  (held-out F1 1.000)
#> [12:18:42]     across donors: F1 median 1, worst 1 over 4 donor(s), 6s
e$summary
#>   depth marker_x marker_y lambda holdout_precision holdout_recall holdout_f1
#> 1     1     CD19      CD3      0                 1              1          1
#>   insample_f1 hull_holdout_f1 cumulative_precision cumulative_recall
#> 1           1          0.9896                    1                 1
#>   cumulative_f1 cells_in_gate targets_in_gate label n_cells
#> 1             1          1300            1300  rest    1300
e$transfer_summary
#>     n_donors_in_cohort n_donors n_scored f1_min f1_median f1_max f1_iqr seconds
#> 75%                  4        4        4      1         1      1      0       6
#>     label
#> 75%  rest
```
