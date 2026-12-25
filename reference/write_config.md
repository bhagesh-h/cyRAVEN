# Write the derived values out as an editable YAML config

A run does not need this file; it derives every value itself. Values in
it override the derived ones.

## Usage

``` r
write_config(
  path,
  derived,
  cofactors,
  spec = default_population_spec(),
  blocks = default_functional_blocks(),
  colmap = default_column_map(),
  valmap = default_value_map(),
  colors = default_colors(),
  transform_method = "arcsinh"
)
```

## Arguments

- path:

  File path.

- derived:

  Per-marker summary of the derived cuts, written under
  `thresholds_derived`.

- cofactors:

  The cofactors.

- spec:

  Population specification mapping population name to marker directions.
  See
  [`default_population_spec()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_population_spec.md).
  Default
  [`default_population_spec()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_population_spec.md).

- blocks:

  Functional-marker blocks. See
  [`default_functional_blocks()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_functional_blocks.md).
  Default
  [`default_functional_blocks()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_functional_blocks.md).

- colmap:

  The colmap. Default
  [`default_column_map()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_column_map.md).

- valmap:

  The valmap. Default
  [`default_value_map()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_value_map.md).

- colors:

  Named list of colours; defaults to the package palette. See
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).
  Default
  [`default_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_colors.md).

- transform_method:

  The transform the cuts are on (`"arcsinh"`, `"logicle"`).

## Value

invisibly, the configuration as a list.

## Details

The cuts of this run are summarised under `thresholds_derived:` (median,
range, sources, number that need review), which no run reads, because
they differ between samples. To fix a cut for every sample, copy a value
to `thresholds:`. The transform is recorded as well, since every cut is
on its scale.
