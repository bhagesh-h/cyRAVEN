# The cuts behind each population that meet a condition

The cuts behind each population that meet a condition

## Usage

``` r
population_cuts_named(freq, spec, thr, scoped, hit, label)
```

## Arguments

- freq:

  frequency table with `sample_id` and `population`.

- spec:

  resolved specification (attribute `cut_scope`).

- thr:

  cuts on the CD45+ cells: `sample_id`, `marker`, `source`.

- scoped:

  cuts within parents: `sample_id`, `marker`, `within`, `source`; or
  NULL.

- hit:

  function of a cut table, TRUE per row that is to be named.

- label:

  function of a cut table, the text per row.

## Value

character per row of `freq`, `""` where no cut is named.
