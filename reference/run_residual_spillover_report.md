# Residual spillover across a cohort

Runs
[`residual_spillover_pairs()`](https://bhagesh-h.github.io/cyRAVEN/reference/residual_spillover_pairs.md)
on every sample, or on up to `max_samples` evenly spaced ones, and
aggregates per panel and pair: median SSI of the brightest and the
dimmest segment, how many samples cross -1 and +1, median residual
slope, slope among the source-positives and its z, coverage, and the
verdict from
[`residual_spillover_verdict()`](https://bhagesh-h.github.io/cyRAVEN/reference/residual_spillover_verdict.md).

## Usage

``` r
run_residual_spillover_report(
  pops,
  gates,
  transforms = NULL,
  panel_of = NULL,
  exclude = character(0),
  max_samples = Inf,
  cores = 1L
)
```

## Arguments

- pops:

  per-sample scoring results, carrying `tmat` and `thresholds`

- gates:

  per-sample gate objects

- transforms:

  named list of transforms per panel, each with `$inv`

- panel_of:

  named vector, sample to panel

- exclude:

  sample ids kept out (controls, QC failures)

- max_samples:

  cap on samples screened.
  [`sample_unmixing_verdict()`](https://bhagesh-h.github.io/cyRAVEN/reference/sample_unmixing_verdict.md)
  can only name a sample that was screened

- cores:

  samples screened at once, by forking

## Value

list(pairs, per_sample), or NULL
