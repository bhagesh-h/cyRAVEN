# The members of an any_of group a sample can score

A member is one condition or a named set of conditions; it is usable
only if every marker it reads is in the panel with a finite cut.

## Usage

``` r
usable_any_of(any_req, avail, thr_pop)
```

## Arguments

- any_req:

  the population's `any_of` list.

- avail:

  markers in the panel.

- thr_pop:

  the population's cuts
  ([`population_cuts()`](https://bhagesh-h.github.io/cyRAVEN/reference/population_cuts.md)).

## Value

list(members (the usable ones), missing (markers that removed one)).
