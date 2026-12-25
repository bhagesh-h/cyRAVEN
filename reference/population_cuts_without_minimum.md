# The cuts behind each population that no density minimum placed

A marker with one mode and no control gets a tail gate above the
dominant mode (see
[`tail_gate_cut()`](https://bhagesh-h.github.io/cyRAVEN/reference/tail_gate_cut.md)).
That is a convention, not a boundary in the data. For a rare functional
population such as cytokine-positive T cells it decides almost the whole
result: on an open ICS data set the CD107a tail gate sat at asinh 2.2
where the manual gate started at 3.9, and the run reported 1,806 CD107a+
CD4 T cells where the manual gate had 68. In ICS the frequency in the
unstimulated sample of the same donor is subtracted from that of the
stimulated one (Maecker et al. 2005,
https://doi.org/10.1186/1471-2172-6-13); without that control the
frequency is not a measurement. This names, per sample and population,
the cuts in its definition, inherited ones included, that had no density
minimum, so the frequency table can say so beside the number.

## Usage

``` r
population_cuts_without_minimum(freq, spec, thr, scoped = NULL)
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

## Value

character per row of `freq`: `"marker (source); ..."`, or `""`.
