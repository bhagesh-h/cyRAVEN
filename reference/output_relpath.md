# Where a file of a flat results folder goes in the layout

Where a file of a flat results folder goes in the layout

## Usage

``` r
output_relpath(rel)
```

## Arguments

- rel:

  paths relative to the results folder as the steps write them
  (`"gate_counts.csv"`, `"gating_qc/S1.png"`).

## Value

the paths in the layout. A path already in a step folder, and a name no
rule covers, are returned unchanged.
