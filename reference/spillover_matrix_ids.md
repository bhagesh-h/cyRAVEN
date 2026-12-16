# Group files by the spillover matrix they hold

Programs write the keyword with different numbers of digits, so two
copies of one matrix are not bit-identical. Matrices with the same
detectors whose coefficients all agree within `tol` count as one; at
1e-4 the difference is 1 unit in a receiver for 10,000 units of the
source.

## Usage

``` r
spillover_matrix_ids(mats, tol = 1e-04)
```

## Arguments

- mats:

  list of matrices, NULL where a file has none

- tol:

  largest difference between coefficients of one matrix

## Value

integer id per file, NA where there is no matrix
