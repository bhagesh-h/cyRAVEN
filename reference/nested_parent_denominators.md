# Each population's denominator for the nested count model

A population with a declared parent is counted against that parent's
count in the same sample; any other population, including Other CD45+
from `--other`, which no `parent:` names, against its CD45+ count
(`n_parent_events`).

## Usage

``` r
nested_parent_denominators(fq, parents)
```

## Arguments

- fq:

  long table with `sample_id`, `population`, `count`, `n_parent_events`.

- parents:

  named character vector, population to parent (NA for none), as
  `attr(spec, "parents")`, or NULL.

## Value

numeric vector, one denominator per row of `fq`.
