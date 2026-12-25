# Check a control and derive a cut from it

Two problems of a cut taken from a control are handled.

## Usage

``` r
control_cut(control_x, sample_x = NULL, q = 0.995, k = 3.5, max_mode_shift = 1)
```

## Arguments

- control_x:

  transformed control values in this channel.

- sample_x:

  transformed sample values in the same channel, used only to check that
  the control is the dimmer of the two.

- q:

  the quantile taken where the control is clean. Default `0.995`.

- k:

  passed to
  [`tail_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/tail_threshold.md).

- max_mode_shift:

  how far above the sample's negative mode the control's may sit, in
  units of the sample's own robust spread, before the control is
  refused. Default `1`.

## Value

a list carrying `threshold` (`NA_real_` where the control is refused),
`verdict`, and the two candidate cuts.

## Details

Bright events in the control. If about one percent of the events are
aggregates, dead cells or a remaining stained population, the 99.5th
percentile lies among them and not at the edge of the negative
population. In one channel of a fluorescence-minus-multiple control the
95th percentile was 1.04 and the 99.5th 5.60, above the 99th percentile
of the full stain. Where the tail is a separate population (a density
minimum above the control's mode), the robust estimate of
[`tail_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/tail_threshold.md)
is used. A broad tail of spreading belongs to the negative population,
and the quantile is kept.

A control that is not dimmer than the sample. A minus control must be
dimmer in the channel it leaves out. If it is brighter, the tube, the
sheet or the unmixing is wrong, and its cut would remove a real
population. The two negative modes are compared in units of the sample's
own spread. A control that fails is reported and not used, and the cut
is taken from the sample's own data.

## Examples

``` r
set.seed(1)
stained <- c(rnorm(3000, 0, 0.4), rnorm(1000, 3, 0.5))
fmo <- rnorm(4000, 0, 0.4)
str(control_cut(fmo, stained))
#> List of 4
#>  $ threshold   : num 0.981
#>  $ verdict     : chr "ok"
#>  $ quantile_cut: num 0.981
#>  $ robust_cut  : num 1.39
```
