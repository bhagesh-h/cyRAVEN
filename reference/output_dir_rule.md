# Which folder rule a flat folder name falls under

A folder a multi-panel run writes once per panel carries `_panel_N`
(`marker_umaps_by_group_panel_1`) and goes where the plain one goes.

## Usage

``` r
output_dir_rule(name)
```

## Arguments

- name:

  folder names.

## Value

row numbers in
[`output_dir_rules()`](https://bhagesh-h.github.io/cyRAVEN/reference/output_dir_rules.md),
NA for none.
