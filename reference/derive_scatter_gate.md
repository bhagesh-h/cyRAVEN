# Derive the leukocyte scatter gate from the FSC-A density

The lower FSC bound is the lowest qualifying valley of log10 FSC-A, the
upper bound a high percentile. The SSC bounds are robust percentiles
within the FSC window.

## Usage

``` r
derive_scatter_gate(
  ex,
  sc,
  fsc_hi_q = 0.999,
  ssc_q = c(0.005, 0.995),
  autofix = FALSE,
  cd45 = NULL,
  lineage = NULL,
  saturated = NULL,
  cd45_on_scale = FALSE
)
```

## Arguments

- ex:

  Numeric expression matrix, events x channels.

- sc:

  The sc.

- fsc_hi_q:

  The fsc hi q. Default `0.999`.

- ssc_q:

  The ssc q. Default `c(0.005, 0.995)`.

- autofix:

  where FSC-A shows no minimum and the debris test cannot be run, keep
  the events instead of cutting at the 60th percentile.
  `--auto-fix-gates` sets it.

- cd45:

  CD45 of every event, or NULL. See
  [`scatter_debris_test()`](https://bhagesh-h.github.io/cyRAVEN/reference/scatter_debris_test.md).

- lineage:

  matrix of lineage-marker values of every event (columns are markers),
  or NULL. Used for the debris test where `cd45` is NULL.

- cd45_on_scale:

  whether `cd45` is on the analysis scale, so that its density minimum
  can be found. Default `FALSE`.

## Value

a list with the bounds (`fsc_lo`, `fsc_hi`, `ssc_lo`, `ssc_hi`), the
logical `mask` of the events inside, how the lower bound was found
(`fsc_source`), a bound that was found but not applied
(`fsc_not_applied`, `fsc_not_applied_source`), the events at the
detector limit (`saturated`, `n_saturated_kept`), the log10 scatter
values and `debris_test`.

## Details

In many files most events are debris below the FSC valley without CD45.
A fixed box at low FSC and SSC would then select debris. The valley
places the gate above the debris for each instrument and sample.

The percentiles remove about 1% of the events. Without the SSC
percentiles the extreme scatter tail can form a mode of its own: on 21
whole-blood files with manual gates, the granulocytes of one sample fell
from 68% to 0.4% of CD45+ cells, because the SSC-A cut moved between
that mode and the granulocytes. Saturated events are removed when the
file is read
([`margin_events()`](https://bhagesh-h.github.io/cyRAVEN/reference/margin_events.md)).
