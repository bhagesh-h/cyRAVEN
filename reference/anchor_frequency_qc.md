# How well the run repeats the anchors' frequencies

The same cells stained, measured and gated in every batch: the spread of
a population's share is the technical error of the whole procedure, the
cut included.

## Usage

``` r
anchor_frequency_qc(freq, anchors, batch_of)
```

## Arguments

- freq:

  population_frequencies table.

- anchors:

  result of
  [`anchor_samples()`](https://bhagesh-h.github.io/cyRAVEN/reference/anchor_samples.md).

- batch_of:

  named batch per sample.

## Value

data.frame, one row per donor and population measured in at least two
batches: `batches`, `mean_pct`, `sd_pct`, `cv_pct`, `min_pct`,
`max_pct`; or NULL.
