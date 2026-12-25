# Resolve a threshold for one marker, recording where the value came from

The first rule that applies is used:

## Usage

``` r
resolve_threshold(
  marker,
  x_parent,
  cfg_value = NULL,
  control_x = NULL,
  control_q = 0.995,
  fallback_q = 0.9,
  override = NULL,
  control_kind = c("control_q995", "fmo_q995", "fmm_q995"),
  control_threshold = NULL,
  adaptive = FALSE,
  floor = -Inf,
  prefer = c("deepest", "lowest"),
  fmo_sets_cut = FALSE,
  tail = c("upper", "lower"),
  tail_gate = !identical(prefer, "lowest"),
  min_rel_depth = 0.3,
  low_peak = TRUE
)
```

## Arguments

- marker:

  Marker name.

- x_parent:

  The x parent.

- cfg_value:

  The cfg value.

- control_x:

  The control x.

- control_q:

  The control q. Default `0.995`.

- fallback_q:

  The fallback q. Default `0.9`.

- override:

  Optional list for this sample and marker carrying `threshold`, and
  optionally `reason` and `set_by`. See
  [`sample_override()`](https://bhagesh-h.github.io/cyRAVEN/reference/sample_override.md).

- control_kind:

  What `control_x` is, which decides the `source` string recorded.
  `"control_q995"` for an unstained tube, `"fmo_q995"` for a
  fluorescence-minus-one control, `"fmm_q995"` for a tube missing
  several reagents at once, whose negative is narrower than a true
  FMO's, so the cut it anchors is permissive. The arithmetic is
  identical in all three cases; they are named apart because they are
  different experiments and support different claims. See
  [`parse_fmo_map()`](https://bhagesh-h.github.io/cyRAVEN/reference/parse_fmo_map.md).

- control_threshold:

  A cut already placed on the control by the caller, used in place of
  `control_q` of `control_x`.
  [`control_cut()`](https://bhagesh-h.github.io/cyRAVEN/reference/control_cut.md)
  produces one and refuses a control that is brighter than the sample,
  which a minus control cannot be. `NULL` by default, in which case the
  quantile is taken here as before.

- adaptive:

  Sweep the kernel bandwidth and try the tail and Otsu rules before
  falling back to a quantile. See
  [`best_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/best_threshold.md).
  `FALSE` by default, because it moves thresholds and a threshold that
  moves moves every frequency beneath it.

- floor:

  No derived cut is accepted at or below this value; see
  [`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md).
  Pass `transform$fn(0, marker)` for a fluorescence marker. Default
  `-Inf`. A manual, config or control cut is not floored: each is a
  decision someone made, not one the density made.

- prefer:

  Passed to
  [`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md)
  and
  [`best_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/best_threshold.md):
  `"lowest"` for a gate that should remove only the negative mode, such
  as CD45. Default `"deepest"`.

- fmo_sets_cut:

  When `TRUE` and the control is a true FMO
  (`control_kind = "fmo_q995"`), the FMO's cut is used even where the
  sample's own valley sits higher, and the source reads
  `fmo_q995_valley_lowered`. The FMO is the published reference for
  where positivity starts (Maecker & Trotter 2006; Cossarizza et al.
  2019), so events between its edge and a higher valley are dim
  positives, not negatives. `FALSE` by default: an FMO argues a cut down
  validly only where its negative is the sample's own, the same cells
  stained the same day, and one FMO tube serves every sample of its
  panel or `control_group`, which this package cannot check against each
  sample; a valley is evidence from the sample itself. Raising a valley
  that sits below the FMO's edge is applied by default, since that errs
  towards fewer false positives. Never applied to an unstained or
  minus-multiple tube: their negatives lack the panel's spreading and
  sit too low to argue a cut down.

- tail:

  which side of the dominant mode a tail gate goes, where one is needed:
  `"upper"` (default) takes the mode to be the negative population;
  `"lower"` is the analyst's declaration that it is the positive one,
  read from `thresholds: <marker>: {tail: lower}`. See
  [`tail_gate_cut()`](https://bhagesh-h.github.io/cyRAVEN/reference/tail_gate_cut.md).

- tail_gate:

  whether a cut with no density minimum may be a tail gate above the
  dominant mode. Default: not under `prefer = "lowest"`, since for CD45
  the dominant mode may be the positive cells. The viability gate passes
  `TRUE`: its floor is the live mode, so a tail gate sits above the
  living cells.

- min_rel_depth:

  passed to
  [`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md).
  Default `0.30`; the viability gate passes a lower value (see
  [`apply_gate_hierarchy()`](https://bhagesh-h.github.io/cyRAVEN/reference/apply_gate_hierarchy.md)).

- low_peak:

  search for a minimum below a weak bright population when the usual
  search finds none
  ([`low_peak_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/low_peak_valley.md)).
  Default TRUE.

## Value

a list: `threshold`, `source` (which rule placed it), `needs_review`,
`override_reason` and `override_by` for a manual cut,
`derived_threshold` and `derived_source` (the cut the sample's own
density gave, when a control placed it), the settings used (`floor`,
`prefer`, `tail`, `min_rel_depth`) and `main_peak`.

## Details

1.  manual override for this sample;

2.  value from the config, for every sample;

3.  density valley within the parent, for markers with two modes;

4.  quantile of a control, for markers with one mode;

5.  tail gate, for markers with one mode and no control
    (`needs_review`);

6.  quantile of the sample, where no tail gate can be placed
    (`needs_review`).

A valley below the value from the control is rejected, because it lies
inside the background.

The tail gate comes before the quantile because a cut at the 90th
percentile reports 10% positive cells in every sample. The tail gate
lies a fixed number of robust standard deviations above the dominant
mode, so a sample without positive cells reports almost none. It serves
the same case as openCyto's `gate_tail`, one mode with a positive tail
(Finak et al. 2014), with a different rule; see
[`tail_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/tail_threshold.md).
It assumes that the dominant mode is negative, which one mode cannot
confirm (see
[`tail_gate_cut()`](https://bhagesh-h.github.io/cyRAVEN/reference/tail_gate_cut.md)),
so the cut is flagged for review. The quantile remains for distributions
without a measurable spread.

An override (0) changes the cut of one sample, while a value under
`thresholds:` (1) changes it for every sample. The two have different
`source` values: `manual` is a cut that a person moved in one sample,
with a recorded reason, and `config` a cut declared for the assay.

## Examples

``` r
set.seed(1)
values <- c(rnorm(3000, 0, 0.4), rnorm(1500, 4, 0.5))
r <- resolve_threshold("CD8", values)
r$threshold
#> [1] 1.678351
r$source
#> [1] "valley"
```
