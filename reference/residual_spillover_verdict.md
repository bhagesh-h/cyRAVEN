# Verdict for one pair from its SSI, trend and coverage

A receiver below the negatives that does not move with the source is a
cell-type background difference (on whole blood, B cells and T cells do
not share one background in every channel), not a compensation error. A
compensation error is proportional to source intensity, so it shows as a
slope among the source-positives themselves.

## Usage

``` r
residual_spillover_verdict(
  ssi,
  coverage,
  trend_z = NA_real_,
  flag = 1,
  min_coverage = 0.1
)
```

## Arguments

- ssi:

  Secondary Stain Index of the brightest segment (median over samples)

- coverage:

  residual-slope coverage (median over samples), or NA

- trend_z:

  slope of receiver on source among the receiver-negative
  source-positives, divided by its standard error (median over samples),
  or NA; \|z\| \> 1.96 is a trend

- flag:

  the SSI magnitude that flags a pair; CompensAID's 1

- min_coverage:

  coverage below which a positive residual is not identifiable;
  AutoSpectral's 0.10

## Value

character verdict
