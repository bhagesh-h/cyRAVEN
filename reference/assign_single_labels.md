# The single label of each cell

Every cell inside the parent gets one label: the most specific declared
population it matches, or the remainder. Counted per sample, the labels
partition the parent, as the compositional tests, the count models and
the colours of the embedding need.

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

Nested definitions: the definition with more conditions is the more
specific one, so a cell in CD4 T cells and in T cells is labelled CD4 T
cells. An `any_of` group counts as one condition, because it restricts a
cell less than the same number of conditions that must all hold.

Two definitions of which neither contains the other can also match one
cell:

- `cross_cut`: a third declared definition is contained in both. CD4 T
  cells and NKT cells both contain T cells. A cell can belong to both
  and takes the label with more conditions. A pair is also a cross-cut
  when either one names the other in `cuts_across:`. `label: false`
  excludes a subset from the labels.

- `competing`: no declared definition is contained in both, for example
  NK cells (CD3- CD56+) and non-classical monocytes (CD3- CD14- CD16+).
  `rule` decides: `"ambiguous"` (default) gives the label "Several
  definitions", and `"conditions"` the label with more conditions.

Competing cells are not assigned by their neighbours. In one data set of
PBMC that agreed with a corrected set of definitions for 35% of the
contested cells, and the rule by number of conditions for 23%. The
remedy is to add the missing condition to a definition.

If two subsets of one lineage have no declared common ancestor, their
overlap is `competing` unless `cuts_across:` is set, and the run gives a
warning.
