# The granulocyte marker that joins CD45 in the mass-cytometry parent gate

In the bivariate gating of the Maxpar Direct Immune Profiling Assay
(technical note PN 400248 B1) granulocytes are gated as CD45lo CD66b+ on
a CD45 vs CD66b plot of the live singlets, so CD66b+ events count as
leukocytes whatever their CD45.

## Usage

``` r
cd45_or_marker(markers)
```

## Arguments

- markers:

  marker names of the panel.

## Value

the CD66b marker name, or NA when the panel has none.
