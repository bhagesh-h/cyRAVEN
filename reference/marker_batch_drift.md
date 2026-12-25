# Per-marker distributional drift between acquisition batches

For each marker, the largest Earth Mover's distance between any two
batches, in analysis units and divided by the within-batch MAD (the
median of the MADs of the batches), so that markers can be compared. The
MAD of all cells together is not used, because it contains the shift
being measured.

## Usage

``` r
marker_batch_drift(
  cells,
  batch_col,
  markers = NULL,
  max_cells = 20000L,
  min_cells = 200L,
  flag_at = 0.5,
  seed = 42L,
  resolution = count_scale()$spike %||% 0
)
```

## Arguments

- cells:

  cell-level table carrying `sample_id`, the batch column, and one
  column per marker on the analysis scale

- batch_col:

  name of the batch column in `cells`

- markers:

  marker columns to test; defaults to every numeric column that is not
  structural and that varies between cells of the same sample (a column
  constant within each sample is a sample attribute such as age)

- max_cells:

  cells sampled per batch before the distances are computed; the
  quantile function stops moving long before the whole batch is used

- min_cells:

  smallest batch worth comparing

- flag_at:

  value of `emd_over_mad` at or above which a marker is flagged

- seed:

  seed for the local RNG stream, which is restored on exit

- resolution:

  smallest spread the ratio is divided by. A marker most cells do not
  carry has a within-batch MAD near zero on ion counts, and any
  difference divided by it is large: CD14 on one public CyTOF data set
  read 10.9 MADs apart with batch medians of 0.002, 0.002 and 0.000.
  Default: one ion count on the analysis scale on `--platform mass` (see
  [`count_scale()`](https://bhagesh-h.github.io/cyRAVEN/reference/count_scale.md)),
  0 otherwise.

## Value

a data.frame ordered by `emd_over_mad`, or NULL

## Details

A flagged marker was measured differently in the batches. If batch and
study group coincide, the difference may also be biological and this
table cannot separate the two. Read Cramer's V from
[`batch_mixing_report()`](https://bhagesh-h.github.io/cyRAVEN/reference/batch_mixing_report.md)
first.

## Examples

``` r
set.seed(1)
x <- example_cohort()
marker_batch_drift(
    x$cells,
    batch_col = "day",
    markers = c("CD3", "CD4", "CD8", "CD19")
)
#>   marker n_batches n_cells_compared emd_max   worst_pair within_batch_mad
#> 3    CD8         2            12919  0.1615 day1 vs day2           0.7789
#> 4   CD19         2            12919  0.1043 day1 vs day2           0.6904
#> 2    CD4         2            12919  0.1212 day1 vs day2           0.9204
#> 1    CD3         2            12919  0.1876 day1 vs day2           2.7756
#>   emd_over_mad       medians_by_batch    verdict
#> 3        0.207 day1=0.160; day2=0.230 consistent
#> 4        0.151 day1=0.115; day2=0.139 consistent
#> 2        0.132 day1=0.240; day2=0.323 consistent
#> 1        0.068 day1=0.805; day2=1.040 consistent
```
