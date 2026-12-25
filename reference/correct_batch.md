# Correct batch effects in the transformed marker matrix

Aligns each marker's distribution across batches, after checking that
batch and biological group can be separated.

## Usage

``` r
correct_batch(
  tmat,
  batch,
  group = NULL,
  markers = NULL,
  max_cramers_v = NULL,
  force = FALSE,
  method = c("quantile", "cluster", "cytonorm"),
  cluster_k = 10L,
  seed = 42L,
  goal = c("group", "pooled")
)
```

## Arguments

- tmat:

  numeric matrix, cells x markers, already transformed

- batch:

  batch label per cell

- group:

  biological group per cell, for the confounding check

- markers:

  markers to correct; defaults to all columns

- max_cramers_v:

  refusal threshold, or NULL (default) for Cohen's "large" association;
  see
  [`cramers_v_limit()`](https://bhagesh-h.github.io/cyRAVEN/reference/cramers_v_limit.md).

- force:

  proceed despite confounding

- method:

  `"quantile"` for one map per marker over the whole file, or
  `"cluster"` (synonym `"cytonorm"`) for one map per marker per cell
  type

- cluster_k:

  number of cell-type clusters when `method = "cluster"`

- seed:

  RNG seed for the clustering, so a run reproduces

- goal:

  "group" or "pooled"; see above.

## Value

list(tmat, cramers_v, corrected, markers, reason, method)

## Details

`method = "quantile"` fits one map per marker over the whole file.
`"cluster"` fits one map per marker and cell type; see
[`align_quantiles_by_cluster()`](https://bhagesh-h.github.io/cyRAVEN/reference/align_quantiles_by_cluster.md).
`"cytonorm"` is accepted as an older name for `"cluster"`, with a note,
since it is not the CytoNorm package.

With `group` supplied and `goal = "group"`, the default, each study
group is aligned towards the batches that every group was measured in;
see
[`align_within_groups()`](https://bhagesh-h.github.io/cyRAVEN/reference/align_within_groups.md).
`goal = "pooled"` aligns every batch towards all samples together, which
assumes that the batches hold the same biology.

The correction is refused, with either method, when Cramer's V between
batch and group exceeds `max_cramers_v`, because it would then remove
the effect of interest. `force = TRUE` applies it anyway and records
this for the run manifest.

Only intensities are corrected. The gates are set in each sample and are
not changed.

## Examples

``` r
set.seed(1)
x <- example_cohort()
markers <- c("CD3", "CD4", "CD8", "CD19", "CD14")
r <- correct_batch(
    as.matrix(x$cells[, markers]),
    batch = x$cells$day,
    group = x$cells$cohort
)
#> [12:18:15]   batch correction [quantile]: corrected across 2 batches (V = 0.010), 5 marker(s); whole-file, one map per marker; each group aligned to the mean of its quantiles over the 2 batch(es) holding every group
r$corrected
#> [1] TRUE
r$cramers_v
#> [1] 0.009672768
# median of the CD3-positive cells per day, before and after
cd3 <- x$cells$CD3 > 2
tapply(x$cells$CD3[cd3], x$cells$day[cd3], median)
#>     day1     day2 
#> 4.453797 4.688593 
tapply(r$tmat[cd3, "CD3"], x$cells$day[cd3], median)
#>     day1     day2 
#> 4.572135 4.568091 
```
