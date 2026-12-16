# The single label of each cell

Every cell inside the parent gets one label: the most specific declared
population it matches, or the catch-all remainder. Counted per sample,
the labels partition the parent, which the compositional tests, the
count models and the embedding colours need.

## Usage

``` r
assign_single_labels(
  masks,
  spec,
  parent,
  rule = c("ambiguous", "conditions"),
  ambiguous_all = FALSE
)
```

## Arguments

- masks:

  named list of logical masks, one per scored population.

- spec:

  the resolved specification (attribute `no_label` honoured).

- parent:

  the parent mask.

- rule:

  `"ambiguous"` or `"conditions"`; see above.

- ambiguous_all:

  `TRUE` labels every cell matching two definitions that are not nested
  "Several definitions", cross-cutting ones included (the
  `--ambiguous-label` behaviour).

## Value

list(labels, overlaps, resolution). `overlaps`: one row per pair of
definitions that are not nested and share cells, with `kind` and
`common_ancestor`. `resolution`: per set of competing definitions, how
many cells got which label by which rule.

## Details

NESTED DEFINITIONS. More conditions means a deeper definition, so a cell
in CD4 T cells and in T cells is labelled CD4 T cells. An `any_of` group
counts as ONE condition, not as its member count: a disjunction
constrains a cell less than the same number of AND terms, so counting
members would rank a loose gate as more specific than a tight one.

DEFINITIONS THAT ARE NOT NESTED. Two definitions where neither contains
the other can both match a cell. They are of two kinds, and the
specification tells them apart:

- `cross_cut`: a third declared definition is contained in both (their
  common ancestor). Classical and HLA-DR-low monocytes both contain
  Monocytes; CD4 T cells and NKT cells both contain T cells. These are
  subsets of one lineage cutting across each other, a cell can genuinely
  be both, and it keeps the label with more conditions. A pair is also a
  cross-cut when either declares the other in `cuts_across:`. A subset
  can be taken out of the label altogether with `label: false`.

- `competing`: no declared definition is contained in both (NK cells,
  CD3- CD56+, and non-classical monocytes, CD3- CD14- CD16+). Two
  lineages claim the same cells, and the number of conditions says
  nothing about which is right. `rule` decides:

  - `"ambiguous"` (default): the label "Several definitions";

  - `"conditions"`: the label with more conditions, as for nested ones.

WHY NO DATA-DRIVEN WINNER. Labelling such cells by their nearest
unambiguous neighbours was tried on a 30-sample PBMC cohort, against the
same run with corrected definitions (non-classical monocytes requiring
HLA-DR+ CD56-). Of 12,950 cells the corrected definitions call NK cells,
the vote gave 4,711 to NK cells and 7,389 to non-classical monocytes; of
2,910 B cells, 73 to B cells. It agreed with the corrected definitions
on 35% of the contested cells, against 23% for the most-conditions rule.
The reason is structural: the contested cells sit exactly where both
definitions' unambiguous cells are excluded, so the nearest of them are
decided by which cut is closer, not by what the cell is. "Several
definitions" is never a wrong lineage; the fix is a definition with the
missing condition.

A spec that declares no common ancestor for two subsets of one lineage
(no Monocytes row) makes their overlap `competing` unless `cuts_across:`
says otherwise; the run's warning says so.
