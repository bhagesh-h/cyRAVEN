# Derive the leukocyte scatter gate from the FSC-A density

WHAT: lower FSC bound = the lowest qualifying valley in log10 FSC-A;
upper bound = a high percentile; SSC bounds = robust percentiles within
the FSC window.

## Usage

``` r
derive_scatter_gate(
  ex,
  sc,
  fsc_hi_q = 0.999,
  ssc_q = c(0.005, 0.995),
  autofix = FALSE,
  cd45 = NULL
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

  where FSC-A shows no minimum, keep the events instead of cutting at
  the 60th percentile. A file whose debris was removed before has no
  debris mode to cut off, and the percentile then discards three cells
  in five whatever they are. `--auto-fix-gates` sets it.

- cd45:

  CD45 of every event, or NULL. Debris carries none: where fewer than
  one in eight events below the percentile reach the median of those
  above it (one in two would, were they the same cells), the events
  below are debris and the percentile stays. Without CD45 this cannot be
  checked.

## Details

WHY THIS IS COUNTER-INTUITIVE AND IMPORTANT: on this data a large
majority of recorded events (roughly two thirds in the test batch) are
sub-cellular debris sitting BELOW the FSC valley, and that debris is
CD45-negative. A conventional "draw a box low on FSC/SSC for
lymphocytes" gate therefore selects debris, not cells. Deriving the
boundary from the valley puts the gate above the debris mode wherever
that mode happens to fall for a given instrument and sample.

WHY THE PERCENTILE TRIMS STAY. They drop about 1% of events by
construction, and an audit against published practice suggested bounding
SSC by its margins instead. Tried, and scored against manual gating on
21 whole-blood files: in one sample the untrimmed top of the SSC
distribution formed a small mode of its own, the SSC-A population cut
then fell between it and the granulocytes, and the granulocytes went
from 68% to 0.4% of CD45+ cells. Saturated events are now removed at
reading as well
([`margin_events()`](https://bhagesh-h.github.io/cyRAVEN/reference/margin_events.md));
the trims are what keeps the extreme scatter tail from becoming a mode.
