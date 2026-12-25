# Find the cells of each defined population in one file

Find the cells of each defined population in one file

## Usage

``` r
score_populations(
  tmat,
  thr,
  parent,
  spec = default_population_spec(),
  hi_thr = NULL,
  quiet = FALSE,
  scoped = NULL,
  ambiguous = getOption("cyraven.ambiguous_label", FALSE),
  overlap_rule = getOption("cyraven.overlap_label", default_overlap_rule()),
  labels = TRUE
)
```

## Arguments

- tmat:

  matrix of transformed marker values (cells x markers, named cols)

- thr:

  named numeric vector of thresholds

- parent:

  logical mask (the CD45+ parent)

- spec:

  Population specification mapping population name to marker directions.
  See
  [`default_population_spec()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_population_spec.md).
  Default
  [`default_population_spec()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_population_spec.md).

- hi_thr:

  named numeric: upper bound for "intermediate" requirements, from
  derive_intermediate_bounds(). A population that needs a marker
  "intermediate" is unavailable when that marker has no upper bound.

- quiet:

  Suppress the per-population NOTEs about `any_of` groups losing a
  member. The gate-uncertainty bootstrap re-scores every population once
  per replicate, and the note is a property of the SPECIFICATION against
  the panel, identical on every replicate, because neither changes.
  Emitted from there it produced 2,120 of 2,399 log lines on a 20-sample
  run, 88% of the log saying one of two things, which buries the NOTEs
  that do differ between samples. Callers that score once leave it FALSE
  and see it once per sample; callers that score in a loop pass TRUE.

- scoped:

  Cuts derived within parent populations, from
  [`derive_scoped_cuts()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_scoped_cuts.md),
  or NULL. Used for every marker the specification's `cut_scope`
  attribute (see
  [`resolve_population_parents()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_population_parents.md))
  places within a parent; without it those markers fall back to the
  CD45+ cut.

- ambiguous:

  Give every cell that matches two definitions, neither nested in the
  other, the label "Several definitions", cross-cutting subsets
  included. Default `getOption("cyraven.ambiguous_label", FALSE)`, which
  `--ambiguous-label` sets.

- overlap_rule:

  How cells claimed by competing definitions are labelled: `"ambiguous"`
  or `"conditions"`; see
  [`assign_single_labels()`](https://bhagesh-h.github.io/cyRAVEN/reference/assign_single_labels.md).
  Default `getOption("cyraven.overlap_label")`, which `--overlap-label`
  sets, else
  [`default_overlap_rule()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_overlap_rule.md).

- labels:

  Compute the single label per cell. Callers that need only the masks
  (the uncertainty bootstrap, scoped cuts) pass `FALSE`.

## Value

list(masks, labels, unavailable, overlaps, overlap_resolution).

## Examples

``` r
set.seed(1)
x <- example_cohort()
p <- x$pops$S01
s <- score_populations(
    p$tmat,
    p$thresholds,
    x$gates$S01$masks$cd45_pos,
    x$spec
)
vapply(s$masks, sum, integer(1))
#> CD4 T cells CD8 T cells     B cells   Monocytes 
#>         559         277         224         383 
table(s$labels)
#> 
#>     B cells CD4 T cells CD8 T cells   Monocytes Other CD45+ 
#>         224         559         277         383         149 
```
