# Compare one sample's gates with the manual ones, event by event

Compare one sample's gates with the manual ones, event by event

## Usage

``` r
manual_event_agreement(
  member,
  masks,
  file_event,
  read_event = NULL,
  map = NULL,
  refused = character(0),
  good = 0.95
)
```

## Arguments

- member:

  data.frame of one membership file: `event` and a 0/1 column per manual
  population, named by path.

- masks:

  named list of cyRAVEN's masks: the gates before the populations
  ([`apply_gate_hierarchy()`](https://bhagesh-h.github.io/cyRAVEN/reference/apply_gate_hierarchy.md))
  and the populations.

- file_event:

  the event number of each row of the masks.

- read_event:

  the event numbers the run read, NULL for the whole file. Others are
  left out of the comparison.

- map:

  data.frame `manual_population`, `cyraven_population`, or NULL to use
  only equal names. A manual population is named by its path or, where
  only one has it, by its last part. cyRAVEN's gates before the
  populations are `leukocytes`, `singlets`, `live` and `CD45+`.

- refused:

  paths not to compare.

- good:

  F1 from which two gates count as the same.

## Value

data.frame: `manual_population`, `cyraven_population`, the columns of
[`event_agreement()`](https://bhagesh-h.github.io/cyRAVEN/reference/event_agreement.md),
`shared_parent` and `f1_in_shared_parent` (the same F1 among the events
that both gatings put into the nearest manual ancestor with a
counterpart), `first_divergent_gate` and `status`.
