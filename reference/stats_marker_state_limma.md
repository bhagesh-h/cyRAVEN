# Differential state by a moderated linear model (limma), beside the rank test

WHY. At three samples per group the smallest exact rank-sum p is 0.10,
so no marker-state row can be significant whatever the effect.
diffcyt-DS-limma (Weber et al. 2019) instead fits one linear model per
population x marker on the per-sample values and moderates each variance
towards the others (empirical Bayes; Smyth 2004), which is possible here
because there are many population x marker features to borrow from. With
a donor block the within-donor correlation is estimated
(`duplicateCorrelation`) and used.

## Usage

``` r
stats_marker_state_limma(
  mfi,
  group_of,
  reference = NULL,
  measure = "median_asinh",
  min_cells = 20L,
  spec = NULL,
  block = NULL
)
```

## Arguments

- mfi:

  population_marker_mfi table.

- group_of:

  named vector, sample id to group.

- reference:

  reference group.

- measure:

  the per-sample value modelled. Default `"median_asinh"`.

- min_cells:

  per-sample floor on the population's cell count.

- spec:

  resolved specification, or NULL.

- block:

  named vector, sample id to donor, or NULL.

## Value

data.frame, or NULL.

## Details

Two multiplicity adjustments are written: BH over every row of a
comparison (`p_adj_BH`), and the two-stage Benjamini-Bogomolov procedure
(`p_adj_BB`): populations are selected by BH on their Simes p, then
markers are adjusted by BH within each selected population at the level
q R / F (R of F populations selected); rows of populations not selected
are NA.

Opt-in (`--state-test limma`): the rank test stays the primary result
until both cohorts have been compared. A population's defining markers
are left out (as
[`stats_marker_state()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_marker_state.md)
does when given the specification).
