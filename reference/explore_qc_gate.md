# Cluster-level QC gate

Clusters coarsely and then judges whole clusters by their marker
profile, as cyCONDOR does, so that no cutoff per event is needed:

## Usage

``` r
explore_qc_gate(
  pos,
  med,
  sizes,
  leukocyte = NULL,
  viability = NULL,
  have_thresholds = FALSE,
  drop_dead = TRUE,
  sat_quantile = 0.99,
  sat_min_fraction = 0.7,
  seed = 42L,
  low_from_pos = have_thresholds
)
```

## Arguments

- pos:

  Positivity matrix from
  [`explore_positivity()`](https://bhagesh-h.github.io/cyRAVEN/reference/explore_positivity.md).

- med:

  Per-cluster medians, clusters x features.

- sizes:

  Cells per cluster.

- leukocyte, viability:

  Channel names, or NULL.

- have_thresholds:

  Whether `pos` was built from per-sample thresholds.

- drop_dead:

  Whether to drop the dead call.

- sat_quantile, sat_min_fraction:

  Saturation rule.

- seed:

  Integer seed.

- low_from_pos:

  Whether the leukocyte (debris) call reads `pos`; TRUE with per-sample
  thresholds, or in blind mode with each file's CD45 debris reference
  (the rest of `pos` then falls back to medians and is not read).

## Value

data.frame with one row per cluster and a `call` column.

## Details

- `debris`: the leukocyte marker is low;

- `dead`: the viability marker is high;

- `saturated`: in the top percentile of most channels at once, which
  means aggregates or doublets.

Where thresholds per sample exist, the calls for the leukocyte and the
viability marker use them.
