# Correct the batches with the anchors

The study group is not consulted: the maps are learned without it. Its
association with the batch is still measured, so the record shows what
the correction had to carry.

## Usage

``` r
correct_batch_anchor(tmat, batch, group = NULL, values, anchors, batch_of)
```

## Arguments

- tmat:

  matrix of the cells to correct, cells x markers, transformed.

- batch, group:

  batch and study group per cell, study samples and anchors.

- values:

  named list of anchor matrices (every gated cell, transformed).

- anchors:

  [`anchor_samples()`](https://bhagesh-h.github.io/cyRAVEN/reference/anchor_samples.md).

- batch_of:

  named batch per sample.

## Value

what
[`correct_batch()`](https://bhagesh-h.github.io/cyRAVEN/reference/correct_batch.md)
returns, with `qc` from
[`anchor_marker_qc()`](https://bhagesh-h.github.io/cyRAVEN/reference/anchor_marker_qc.md).
Nothing is corrected when a batch has no usable anchor: its samples
would stay on another scale than the rest.
