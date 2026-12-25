# The live share of a sample's CD45+ singlets

The fraction of CD45+ single cells that passed the viability gate:
`sum(cd45_pos) / sum(single_cells & cd45_x > cd45_threshold)` (OR the
granulocyte condition of mass data,
[`cd45_parent_pass()`](https://bhagesh-h.github.io/cyRAVEN/reference/cd45_parent_pass.md)).
It turns a share of live CD45+ cells into a share of all CD45+ cells,
the denominator a haemogram's WBC describes. 1 when no viability gate
was applied, NA when it cannot be formed.

## Usage

``` r
live_share_of_cd45(g)
```

## Arguments

- g:

  one sample's gate object from
  [`apply_gate_hierarchy()`](https://bhagesh-h.github.io/cyRAVEN/reference/apply_gate_hierarchy.md).

## Value

a number in (0, 1\], or NA.
