# Apply the full gate hierarchy to one file

Chain: all events -\> leukocytes (scatter) -\> single cells -\> live -\>
CD45+. Each step degrades gracefully: a missing viability dye or missing
CD45 skips that step with a warning rather than aborting, because a
panel that lacks one is still analysable.

## Usage

``` r
apply_gate_hierarchy(
  rd,
  cofactor,
  cfg = list(),
  control_ref = NULL,
  singlet_k = 3,
  viability_name = NULL,
  cd45_name = "CD45",
  transform = NULL,
  overrides = NULL,
  autofix = FALSE,
  adaptive = FALSE,
  dead_side = c("upper", "lower"),
  lineage_markers = NULL,
  viability_fmo = NULL
)
```

## Arguments

- rd:

  The rd.

- cofactor:

  Arcsinh cofactor. See
  [`derive_cofactor()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_cofactor.md).

- cfg:

  The cfg. Default [`list()`](https://rdrr.io/r/base/list.html).

- control_ref:

  The control ref.

- singlet_k:

  The singlet k. Default `3`.

- viability_name:

  The viability name.

- cd45_name:

  The cd45 name. Default `"CD45"`.

- transform:

  Intensity transform from
  [`make_transform()`](https://bhagesh-h.github.io/cyRAVEN/reference/make_transform.md).
  Defaults to arcsinh with `cofactor`.

- overrides:

  Optional per-marker override entries for this sample, as returned by
  indexing the config's `sample_overrides` block by sample id. See
  [`sample_override()`](https://bhagesh-h.github.io/cyRAVEN/reference/sample_override.md).
  By default there are none.

- autofix:

  Skip a hierarchy gate whose threshold came from `quantile_fallback`,
  carrying its parent through unchanged. Such a gate has its retention
  decided by the fallback constant rather than by the data, so it keeps
  a fixed share of the parent whatever the sample holds. `FALSE` by
  default, because skipping a gate changes every count in an affected
  file. See
  [`gate_needs_autofix()`](https://bhagesh-h.github.io/cyRAVEN/reference/gate_needs_autofix.md).

- adaptive:

  Sweep the kernel bandwidth and try the tail and Otsu rules before
  falling back to a quantile, for both hierarchy gates. See
  [`best_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/best_threshold.md).
  `FALSE` by default, because it moves thresholds.

- dead_side:

  `"upper"` (dead cells bright, the default: amine-reactive and DNA
  dyes) or `"lower"` (a live-cell dye, bright on the living).

- lineage_markers:

  markers the configuration gates on, for the scatter gate's debris test
  where the panel has no CD45. See
  [`scatter_debris_test()`](https://bhagesh-h.github.io/cyRAVEN/reference/scatter_debris_test.md).
  NULL by default.

- viability_fmo:

  untransformed viability-dye values of the singlets of an FMO declared
  for the dye (`fmo_for`), or NULL. Where the dye shows no minimum it
  sets the cut at its 99.5th percentile: dead cells that are few and dim
  make no mode of their own.

## Value

list of masks, derived geometry, thresholds, and a tidy counts table

## Examples

``` r
set.seed(1)
x <- example_cohort()
g <- apply_gate_hierarchy(
    x$reads$S01,
    cofactor = x$transform$params$cofactor
)
#> [12:17:43]   viability 'Viability' threshold 1.37 (valley)
#> [12:17:43]   CD45 threshold 1.02 (valley)
g$counts
#>   sample_id         gate count pct_of_parent pct_of_all
#> 1       S01   all_events  2000     100.00000     100.00
#> 2       S01   leukocytes  1877      93.85000      93.85
#> 3       S01 single_cells  1817      96.80341      90.85
#> 4       S01   live_cells  1680      92.46010      84.00
#> 5       S01     cd45_pos  1592      94.76190      79.60
```
