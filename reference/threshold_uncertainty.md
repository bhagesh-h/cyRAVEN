# Uncertainty in one per-sample threshold

Returns the standard uncertainty of the cut in the units of `x`: the
component from finite sampling, the component from the settings of the
placement, and their quadrature sum.

## Usage

``` r
threshold_uncertainty(
  x,
  source = "valley",
  B = 100L,
  seed = 42L,
  max_events = 20000L,
  fallback_q = 0.9,
  grid = valley_setting_grid(),
  floor = -Inf,
  prefer = "deepest",
  tail = "upper",
  min_rel_depth = 0.3
)
```

## Arguments

- x:

  parent-gate values for one marker in one sample, on the analysis scale

- source:

  derivation string from
  [`resolve_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md)

- B:

  bootstrap replicates

- seed:

  seed for the local RNG stream

- max_events:

  cap on events per bootstrap replicate. When the parent holds more
  events, the replicates are an m-out-of-n bootstrap and their SD is
  rescaled to the parent's size: by (m/n)^(1/3) for valley and tail
  cuts, by (m/n)^(1/2) for quantile cuts

- fallback_q:

  the quantile
  [`resolve_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md)
  falls back to

- grid:

  setting combinations for the method component

- floor:

  the floor
  [`resolve_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md)
  placed the cut under, so every resampled cut obeys the same rule.
  Default `-Inf`.

- prefer:

  the valley preference the cut was placed with; see
  [`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md).
  Default `"deepest"`.

- tail:

  the side a `tailgate` cut was placed on, as
  [`resolve_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md)
  recorded it. Default `"upper"`.

- min_rel_depth:

  the depth the cut was placed with; the setting sweep scales its depths
  by `min_rel_depth / 0.30`. Default `0.30`.

## Value

list(u_sampling, u_method, u_combined, rel_depth, valley_rate, n_events,
basis)

## Details

`source` is the string that
[`resolve_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md)
recorded for the threshold:

- `config`: the value was declared and not estimated, so its uncertainty
  is zero.

- `valley`: both components are computed.

- `quantile_fallback`: the sampling uncertainty is the bootstrap spread
  of the quantile. The method component varies the quantile itself and
  is usually large, because the choice of 0.90 is arbitrary.

- `control_q995` and `control_q995_valley_rejected`: the cut comes from
  a control tube that is not passed here. Both components are NA, with a
  reason.

- `tailgate`: the sampling uncertainty is the bootstrap spread of the
  tail cut. The method component varies the multiple of the robust SD.

- `peer_median`: `--auto-fix-gates` took the cut from the other samples
  (see
  [`peer_cut_replacements()`](https://bhagesh-h.github.io/cyRAVEN/reference/peer_cut_replacements.md)).
  NA, with a reason.

## Examples

``` r
set.seed(1)
values <- c(rnorm(3000, 0, 0.6), rnorm(1500, 3, 0.6))
threshold_uncertainty(values, B = 20)
#> $u_sampling
#> [1] 0.1171072
#> 
#> $u_method
#> [1] 0.05620628
#> 
#> $u_combined
#> [1] 0.1298971
#> 
#> $rel_depth
#> [1] 0.8792453
#> 
#> $valley_rate
#> [1] 1
#> 
#> $n_events
#> [1] 4500
#> 
#> $basis
#> [1] "valley bootstrap; sweep over bins, smoothing and depth"
#> 
```
