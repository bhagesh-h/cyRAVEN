# Group files into panels by their exact marker set

The markers define the feature space. Files with different markers have
no common space, so they are not embedded together.

## Usage

``` r
fingerprint_panels(reads, labels = NULL, optional = character(0))
```

## Arguments

- reads:

  Named list of objects returned by
  [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md).

- labels:

  Vector of labels, one per row of coords.

- optional:

  Marker names that are left out of the comparison, so that a reagent
  present in only some files does not divide the cohort into two panels.
  They are scored where present and unavailable elsewhere. Default none.

## Value

list(assignment = named character (sample_id -\> panel), panels = list)

## Examples

``` r
set.seed(1)
x <- example_cohort()
fp <- fingerprint_panels(x$reads)
fp$assignment
#>       S01       S02       S03       S04       S05       S06       S07       S08 
#> "panel_1" "panel_1" "panel_1" "panel_1" "panel_1" "panel_1" "panel_1" "panel_1" 
fp$panels[[1]]$markers
#> [1] "CD14"      "CD19"      "CD3"       "CD38"      "CD4"       "CD45"     
#> [7] "CD8"       "Viability"
```
