# Resolve `parent:` declarations in a population specification

A cut on the whole CD45+ parent sits wherever the lineages that dominate
that mixture put a valley, which is not where a subset is defined.
Regulatory T cells are CD25+ CD127lo within CD4+ T cells (Santegoets et
al. 2015), and the CD25 valley across all leukocytes is not the one that
separates them from activated conventional CD4 T cells (Seddiki et al.
2006); monocyte subsets are split by CD14 and CD16 within monocytes
(Abeles et al. 2012). Gating templates express this as a hierarchy, each
gate derived on its parent's events (openCyto; Finak et al. 2014).

## Usage

``` r
resolve_population_parents(spec)
```

## Arguments

- spec:

  population specification as read from YAML.

## Value

the specification with every `parent:` resolved, carrying attributes
`cut_scope` and `parents` (absent when no population names a parent) and
`no_label`.

## Details

A population may name another in its `parent:` key:

    Tregs:
      parent: CD4 T cells
      CD25: above
      CD127: below

Its own markers' cuts are then derived on the parent's events (see
[`derive_scoped_cuts()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_scoped_cuts.md)),
and it is scored within the parent. The parent's conditions are merged
into the child here, so the definition every other part of the package
reads is the complete one; attribute `cut_scope` records, per population
and marker, which parent's events that marker's cut comes from (NA for
the CD45+ cut), and `parents` the declared parent of each population.

A child may not re-declare a marker its parent requires in a different
direction, and parent and child cannot both carry an `any_of` group:
both would leave the child's relation to its parent undefined.

A population may also carry `label: false`. It is still scored and
reported in every frequency table, but takes no part in the single label
per cell
([`assign_single_labels()`](https://bhagesh-h.github.io/cyRAVEN/reference/assign_single_labels.md)).
And it may carry `cuts_across: [A, B]`, which declares that it shares
cells with A and B legitimately (NKT-like cells across CD4 and CD8 T
cells, where no T-cell population is declared to be their common
ancestor): their shared cells take the label with more conditions. Both
keys are removed here; the names are kept in attributes `no_label` and
`cuts_across`. A `pair:` condition (two markers and the side of a
diagonal line, see
[`pair_projection()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_projection.md))
is turned into a condition on a derived channel; its markers are kept in
attribute `pairs`. A `contour:` condition (two markers and the side of
the mixture cluster wanted, see
[`contour_fit()`](https://bhagesh-h.github.io/cyRAVEN/reference/contour_fit.md))
likewise; its settings are kept in attribute `contours`.

## Examples

``` r
spec <- list(
    "T cells" = list(CD3 = "above"),
    "CD4 T cells" = list(parent = "T cells", CD4 = "above")
)
resolved <- resolve_population_parents(spec)
resolved[["CD4 T cells"]]
#> $CD3
#> [1] "above"
#> 
#> $CD4
#> [1] "above"
#> 
attr(resolved, "parents")
#>     T cells CD4 T cells 
#>          NA   "T cells" 
```
