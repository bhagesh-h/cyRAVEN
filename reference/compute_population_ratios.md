# Derived abundance ratios (e.g. CD4:CD8), from the config's `ratios:` block

Each ratio names its numerator and denominator population. The names are
those of the `populations:` block, so ratios can be defined for any
configuration.

## Usage

``` r
compute_population_ratios(freq, ratios)
```

## Arguments

- freq:

  population_frequencies table (sample_id, population, pct_of_cd45_pos,
  is_control)

- ratios:

  named list from cfg\$ratios; each entry has `numerator` and
  `denominator` (population names from `populations:`) and an optional
  `label`

## Value

data.frame(sample_id, ratio, population (=label), numerator,
denominator, numerator_pct, denominator_pct, value, is_control), or NULL

## Examples

``` r
set.seed(1)
x <- example_cohort()
ratios <- list(
    cd4_cd8 = list(
        label = "CD4:CD8 ratio",
        numerator = "CD4 T cells",
        denominator = "CD8 T cells"
    )
)
compute_population_ratios(x$freq, ratios)
#>     sample_id   panel   ratio    population   numerator denominator
#> S01       S01 panel_1 cd4_cd8 CD4:CD8 ratio CD4 T cells CD8 T cells
#> S02       S02 panel_1 cd4_cd8 CD4:CD8 ratio CD4 T cells CD8 T cells
#> S03       S03 panel_1 cd4_cd8 CD4:CD8 ratio CD4 T cells CD8 T cells
#> S04       S04 panel_1 cd4_cd8 CD4:CD8 ratio CD4 T cells CD8 T cells
#> S05       S05 panel_1 cd4_cd8 CD4:CD8 ratio CD4 T cells CD8 T cells
#> S06       S06 panel_1 cd4_cd8 CD4:CD8 ratio CD4 T cells CD8 T cells
#> S07       S07 panel_1 cd4_cd8 CD4:CD8 ratio CD4 T cells CD8 T cells
#> S08       S08 panel_1 cd4_cd8 CD4:CD8 ratio CD4 T cells CD8 T cells
#>     numerator_pct denominator_pct     value is_control
#> S01      35.11307        17.39950 2.0180505      FALSE
#> S02      21.32353        20.58824 1.0357143      FALSE
#> S03      36.55385        18.52308 1.9734219      FALSE
#> S04      19.86172        26.52420 0.7488152      FALSE
#> S05      35.23154        18.02253 1.9548611      FALSE
#> S06      18.80706        25.92818 0.7253521      FALSE
#> S07      35.81998        19.60543 1.8270440      FALSE
#> S08      17.14109        21.03960 0.8147059      FALSE
```
