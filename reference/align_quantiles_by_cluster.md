# Align quantiles within each cell type instead of over the whole file

A map fitted to the whole file moves every cell in the same way. A batch
effect usually differs between bright and dim populations, and the
pooled distribution also depends on which cell types the sample holds.
One map per cell type avoids both problems. This is the idea of CytoNorm
(Van Gassen et al. 2020; Quintelier et al. 2025).

## Usage

``` r
align_quantiles_by_cluster(
  tmat,
  batch,
  markers,
  k = 10L,
  seed = 42L,
  group = NULL,
  goal = "batch_mean"
)
```

## Arguments

- tmat:

  numeric matrix, cells x markers, already transformed

- batch:

  batch label per cell

- markers:

  markers to align

- k:

  number of cell-type clusters to fit

- seed:

  RNG seed, passed through so a run reproduces

## Value

list(tmat, clusters, method)

## Details

CytoNorm itself is not called: it is installed from GitHub only, and it
reads and writes FCS files, while the correction here works on the
matrix in memory. The cell types come from
[`run_unsupervised_clusters()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_unsupervised_clusters.md).

Cells without a cluster (incomplete cases) are aligned with the map of
the whole file, and their number is logged.
