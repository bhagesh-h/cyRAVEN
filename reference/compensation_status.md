# Compensation status and spillover matrix of every file

One row per file. Files holding the same matrix share a `matrix_id`
([`spillover_matrix_ids()`](https://bhagesh-h.github.io/cyRAVEN/reference/spillover_matrix_ids.md));
`matrix_n_dates` and `matrix_span_days` are the acquisition dates that
matrix was used on. A matrix is right for the instrument settings and
reagents its controls were recorded with, so one matrix over a long span
is a reason to look at
[`residual_spillover_pairs()`](https://bhagesh-h.github.io/cyRAVEN/reference/residual_spillover_pairs.md),
not an error in itself. `max_diff_from_median` is the largest absolute
difference between a file's coefficients and the median, coefficient by
coefficient, over the files with the same detectors.

## Usage

``` r
compensation_status(reads)
```

## Arguments

- reads:

  per-sample reads, each carrying `compensation`, the matrix `spillover`
  ([`maybe_compensate()`](https://bhagesh-h.github.io/cyRAVEN/reference/maybe_compensate.md))
  and `keywords`

## Value

data.frame, or NULL without reads

## Details

`flags` names what a reader should look at:

- `no off-diagonal values`: the matrix compensates nothing;

- `negative coefficient`: a fluorochrome cannot emit negative light,
  though a fitted matrix can hold small negative values;

- `coefficient above 1`: a fluorochrome brighter in another detector
  than in its own;

- `several matrices on one acquisition date`: files of one day and one
  panel were not compensated alike.

## Examples

``` r
set.seed(1)
x <- example_cohort()
# the simulated files hold no spillover matrix; give each one a matrix
detectors <- c("FITC-A", "PE-A")
for (s in names(x$reads)) {
    x$reads[[s]]$spillover <- matrix(
        c(1, 0.01, 0.15, 1),
        2,
        dimnames = list(NULL, detectors)
    )
}
x$reads$S04$spillover[1, 2] <- 0.35
status <- compensation_status(x$reads)
status[, c(
    "sample_id",
    "max_off_diagonal",
    "max_pair",
    "matrix_id",
    "max_diff_from_median"
)]
#>   sample_id max_off_diagonal       max_pair matrix_id max_diff_from_median
#> 1       S01             0.15 FITC-A -> PE-A         1                  0.0
#> 2       S02             0.15 FITC-A -> PE-A         1                  0.0
#> 3       S03             0.15 FITC-A -> PE-A         1                  0.0
#> 4       S04             0.35 FITC-A -> PE-A         2                  0.2
#> 5       S05             0.15 FITC-A -> PE-A         1                  0.0
#> 6       S06             0.15 FITC-A -> PE-A         1                  0.0
#> 7       S07             0.15 FITC-A -> PE-A         1                  0.0
#> 8       S08             0.15 FITC-A -> PE-A         1                  0.0
```
