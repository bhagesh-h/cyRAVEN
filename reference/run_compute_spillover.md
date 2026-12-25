# Compute the run's spillover matrix and write it

Reads the single stains, computes the matrix
([`compute_spillover()`](https://bhagesh-h.github.io/cyRAVEN/reference/compute_spillover.md))
for the detectors that carry a marker in the samples, and writes
`spillover_controls.csv`, `spillover_check.csv` and the matrix. The
matrix is `spillover_matrix.csv` when every such detector has an
accepted control. Otherwise it is written as
`spillover_matrix_unconfirmed.csv` and the run stops, naming the
controls.

## Usage

``` r
run_compute_spillover(opt, fcs, ignore = NULL)
```

## Arguments

- opt:

  the run's options.

- fcs:

  the samples' FCS files.

- ignore:

  channels the run ignores.

## Value

path of the matrix.
