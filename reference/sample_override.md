# Look up a per-sample, per-marker threshold override

Reads the `sample_overrides:` block of the config, which is keyed on
sample identifier and then on marker:

## Usage

``` r
sample_override(overrides, sample_id, marker)
```

## Arguments

- overrides:

  the `sample_overrides` list, or NULL

- sample_id:

  sample identifier

- marker:

  marker name

## Value

a list carrying at least `threshold`, or NULL when none applies

## Details

    sample_overrides:
      D07:
        CCR7:
          threshold: 2.15
          reason: "valley found inside the negative mode, see gating_qc.png"
          set_by: "initials or name"

Sample and marker names must match `thresholds_used.csv` exactly.
Entries for samples or markers that are not in the run have no effect,
so that a config can be used for several cohorts. They are listed once
by
[`report_unused_overrides()`](https://bhagesh-h.github.io/cyRAVEN/reference/report_unused_overrides.md).

## Examples

``` r
overrides <- list(
    S01 = list(
        CCR7 = list(
            threshold = 2.1,
            reason = "shoulder, not a valley",
            set_by = "analyst"
        )
    )
)
sample_override(overrides, "S01", "CCR7")$threshold
#> [1] 2.1
sample_override(overrides, "S02", "CCR7")
#> NULL
```
