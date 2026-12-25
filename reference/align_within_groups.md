# Align each batch towards a goal that respects the design

One pooled reference assumes that every batch holds the same mixture of
samples. Where one batch holds mostly patients and another mostly
controls, it would reduce the difference between the groups along with
the batch effect (Schuyler et al. 2019). CytoNorm 2.0 adapts the
reference to the design for this reason (Quintelier et al. 2025).

## Usage

``` r
align_within_groups(x, batch, group = NULL, goal = "batch_mean")
```

## Arguments

- x:

  numeric vector for one marker.

- batch:

  batch label per cell.

- group:

  study group per cell, or NULL for one goal over all cells.

- goal:

  passed to
  [`align_quantiles()`](https://bhagesh-h.github.io/cyRAVEN/reference/align_quantiles.md).

## Value

numeric vector, corrected.

## Details

Each study group is therefore aligned separately, towards the mean of
its quantiles over the batches in which every group was measured (see
[`common_batches()`](https://bhagesh-h.github.io/cyRAVEN/reference/common_batches.md)
and
[`align_quantiles()`](https://bhagesh-h.github.io/cyRAVEN/reference/align_quantiles.md)).
Cells without a group are aligned towards the same batches. If the
groups used different batches, their references would carry different
batch effects and the correction itself would create a difference
between groups. Where no batch holds every group nothing is moved. With
anchor samples in the sheet,
[`correct_batch_anchor()`](https://bhagesh-h.github.io/cyRAVEN/reference/correct_batch_anchor.md)
learns the maps from them.
