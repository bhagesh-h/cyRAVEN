# Count-model differential abundance, as diffcyt-DA-edgeR

Count-model differential abundance, as diffcyt-DA-edgeR

## Usage

``` r
stats_edger_abundance(
  counts,
  group_of,
  reference = NULL,
  min_cells = 3L,
  min_samples = NULL,
  min_n = 3L,
  test = c("lrt", "ql"),
  norm = c("none", "TMM"),
  block = NULL,
  offset_counts = NULL
)
```

## Arguments

- counts:

  long table with `sample_id`, `population`, `count` (exclusive labels),
  and optionally `is_control`/`qc_status`.

- group_of:

  named vector, sample id to group.

- reference:

  reference group, or NULL for the first.

- min_cells, min_samples:

  a population is tested when it holds at least `min_cells` cells in at
  least `min_samples` samples (default half of them).

- min_n:

  fewest samples per group for a group to be tested.

- test:

  `"lrt"` (glmFit + glmLRT, as diffcyt-DA-edgeR) or `"ql"` (glmQLFit +
  glmQLFTest, which carries the uncertainty of the dispersion estimate
  and is the edgeR authors' recommendation at small n; Lund et al. 2012,
  Chen, Lun and Smyth 2016).

- norm:

  `"none"` (library size = column sums, the diffcyt default) or `"TMM"`
  (edgeR::calcNormFactors), which one expanding population cannot move.

- block:

  named vector, sample id to donor, or NULL. When given, the design is
  `~ donor + group`, so repeated samples of one donor are compared
  within that donor.

- offset_counts:

  matrix, population x sample, of each count's denominator (a parent
  population's count), or NULL. Used as the model's offset, so each
  population is tested as a share of its parent.

## Value

data.frame, one row per population and comparison, or NULL.
