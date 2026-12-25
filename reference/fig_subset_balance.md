# One population's two subsets against each other, per timepoint

For subsets that divide one compartment, such as Vd1 and Vd2 among
gamma-delta T cells or CD4 and CD8 among T cells. Drawn together, a
shift between them is visible even when the size of the compartment does
not change.

## Usage

``` r
fig_subset_balance(
  freq,
  smap,
  outfile,
  pairs = list(c("Vd1 T cells", "Vd2 T cells"), c("CD4 T cells", "CD8 T cells")),
  value_col = "pct_of_cd45_pos"
)
```

## Arguments

- freq:

  population_frequencies table.

- smap:

  Sample map carrying `timepoint` and `patient_id`.

- outfile:

  Destination PNG.

- pairs:

  List of two-element character vectors naming the subsets.

- value_col:

  Column to plot.

## Value

invisibly, `outfile`, or `NULL` when there was nothing to draw.
