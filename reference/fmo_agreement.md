# Distance between a derived cut and its FMO-anchored equivalent

Positive means that the cut from the sample's own density lies above the
cut from the control, negative that it lies below.

## Usage

``` r
fmo_agreement(
  thr_all,
  fmo_thresholds,
  unc = NULL,
  agree_at = 1,
  disagree_at = 3
)
```

## Arguments

- thr_all:

  the thresholds table, carrying `sample_id`, `marker`, `threshold` and
  `source`

- fmo_thresholds:

  data.frame of `sample_id`, `marker`, `fmo_threshold`, `fmo_sample`,
  and optionally `fmo_verdict` from
  [`control_cut()`](https://bhagesh-h.github.io/cyRAVEN/reference/control_cut.md).
  A row whose `fmo_threshold` is `NA` is a control that was refused, and
  is reported as such rather than compared.

- unc:

  optional `thresholds` element of
  [`run_gate_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_gate_uncertainty.md),
  used to scale the distance. A cut the control supplied has no
  uncertainty of its own, because the events it came from are in a
  separate tube, so those rows carry `distance` but not `distance_in_u`.
  The scaled verdict is available for the rows where the sample's own
  cut was the one applied.

- agree_at:

  distance in uncertainties within which the two agree

- disagree_at:

  distance beyond which they are reported as disagreeing

## Value

a data.frame, or NULL

## Details

`distance_in_u` is the distance in units of the standard uncertainty of
the threshold (`threshold_uncertainty.csv`). Up to about one, the two
agree within their precision. Above about three they differ by more than
the uncertainty explains: a derived cut far above the FMO loses positive
cells, and one far below counts spillover as positive.

## Examples

``` r
set.seed(1)
x <- example_cohort()
# cuts from an FMO control for CD38, and the uncertainty of each sample's cut
fmo <- data.frame(
    sample_id = x$samples$sample_id,
    marker = "CD38",
    fmo_threshold = 1.4,
    fmo_sample = "FMO_CD38",
    fmo_verdict = "ok"
)
unc <- data.frame(
    sample_id = x$samples$sample_id,
    marker = "CD38",
    u_combined = 0.12
)
a <- fmo_agreement(x$thresholds, fmo, unc)
a[, c("sample_id", "derived_threshold", "distance_in_u", "verdict")]
#>   sample_id derived_threshold distance_in_u
#> 3       S03            1.6920          2.43
#> 8       S08            1.6137          1.78
#> 4       S04            1.6050          1.71
#> 7       S07            1.5026          0.85
#> 2       S02            1.4968          0.81
#> 1       S01            1.4760          0.63
#> 5       S05            1.3695         -0.25
#> 6       S06            1.4109          0.09
#>                                    verdict
#> 3 differs from the FMO, within explanation
#> 8 differs from the FMO, within explanation
#> 4 differs from the FMO, within explanation
#> 7                  corroborated by the FMO
#> 2                  corroborated by the FMO
#> 1                  corroborated by the FMO
#> 5                  corroborated by the FMO
#> 6                  corroborated by the FMO
```
