# Unlabelled channels on the metals of mass-cytometry viability stains

The two metal viability stains are the rhodium intercalator (103Rh; the
live/dead indicator of the Maxpar Direct Immune Profiling Assay, applied
before fixation) and cisplatin (194-198Pt). Panels often leave their
channel without a target, e.g. "103Rh", so it is no marker and the
viability dye is not found by name. Both metals have other uses (Rh
intercalator as a DNA stain of fixed cells, platinum for barcoding), so
this only names the channels for the log; it does not pick one.

## Usage

``` r
viability_metal_candidates(nm, desc)
```

## Arguments

- nm, desc:

  `$PnN` and `$PnS` values.

## Value

isotope names (e.g. "Rh103") of unlabelled channels on these metals.
