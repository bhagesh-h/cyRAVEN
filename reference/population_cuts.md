# The cuts one population is scored with in one sample

The CD45+ cuts, with every marker the population's specification places
within a parent replaced by the cut derived on that parent's events (see
[`resolve_population_parents()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_population_parents.md)
and
[`derive_scoped_cuts()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_scoped_cuts.md)).
Shared by
[`score_populations()`](https://bhagesh-h.github.io/cyRAVEN/reference/score_populations.md)
and the gate export, so a written gate uses the cut the population was
counted with.

## Usage

``` r
population_cuts(nm, spec, thr, hi_thr = NULL, scoped = NULL)
```

## Arguments

- nm:

  population name.

- spec:

  resolved specification, carrying attribute `cut_scope`.

- thr:

  named CD45+ cuts.

- hi_thr:

  named CD45+ upper bounds, or NULL.

- scoped:

  the
  [`derive_scoped_cuts()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_scoped_cuts.md)
  result, or NULL.

## Value

list(thr, hi).
