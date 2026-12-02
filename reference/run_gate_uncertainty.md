# Run the whole uncertainty analysis over a scored cohort

Driver called by
[`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)
after populations are scored. It touches nothing the pipeline has
already computed.

## Usage

``` r
run_gate_uncertainty(
  pops,
  gates,
  verdicts,
  panel_of,
  spec,
  B = 100L,
  seed = 42L,
  max_events = 20000L,
  lod_events = 20L,
  loq_events = 50L,
  cores = 1L
)
```

## Arguments

- pops:

  the per-sample scoring results

- gates:

  the per-sample gate objects

- verdicts:

  the per-sample staining verdicts

- panel_of:

  named character vector mapping sample to panel

- spec:

  population specification

- B:

  bootstrap replicates

- seed:

  base seed

- max_events:

  cap on events per replicate

- lod_events:

  events below which a population is not called detected

- loq_events:

  events below which a population is detected but not quantified

- cores:

  samples processed at once (forked workers, Unix only). The numbers do
  not depend on it. Default 1L.

## Value

list(thresholds, frequencies, budget), each a data.frame or NULL
