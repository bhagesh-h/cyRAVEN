# Which samples are anchors, and which of them the maps are learned from

Which samples are anchors, and which of them the maps are learned from

## Usage

``` r
anchor_samples(smap)
```

## Arguments

- smap:

  the sample sheet, with `sample_id` and `anchor`; `anchor_set` and
  `patient_id` are optional.

## Value

data.frame `sample_id`, `set`, `donor`, `role` (`fit` or `held out`), or
NULL without anchors. With several sets the maps are learned from "A",
or from the first by name where none is called so.
