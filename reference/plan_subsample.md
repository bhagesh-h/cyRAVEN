# Draw a size-balanced subsample of gated cells across samples

Returns row indices per sample. Event counts differ by orders of
magnitude between files, and without a limit the largest file would
dominate the embedding.

## Usage

``` r
plan_subsample(n_per_sample, cap = 20000L, equalise = TRUE, total_cap = NULL)
```

## Arguments

- n_per_sample:

  named integer vector: sample_id -\> number of gated cells.

- cap:

  maximum cells to take from any one sample.

- equalise:

  if TRUE, take min(cap, lower quartile of N) from every sample, or all
  of a sample's cells where it has fewer; if FALSE, take min(cap, N) per
  sample.

- total_cap:

  optional overall ceiling on embedded cells; the per-sample allowance
  is reduced proportionally if the total would exceed it.

## Value

named integer vector: sample_id -\> number of cells to draw.

## Details

The limit is the lower quartile of the counts. Samples below it
contribute every cell. The count of the smallest sample is not used,
because one small sample would then shrink all others: on one cohort a
sample with 393 CD45+ cells reduced a map of 59,000 cells to 5,895.

## Examples

``` r
set.seed(1)
plan_subsample(c(S01 = 5000, S02 = 800, S03 = 12000), cap = 2000)
#>  S01  S02  S03 
#> 2000  800 2000 
```
