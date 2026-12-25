# Fixed colours for sex and study group

Sex and study group appear in many figures, so each keeps the same
colours in all of them. The reference group is green; it is set by
run_cyraven() from `--reference-group` (see set_reference_group()).
Returns NULL for other variables, which use pop_palette().

## Usage

``` r
semantic_colours(levels, reference = reference_group(), colors = fcs_colors())
```

## Arguments

- levels:

  Character vector of factor levels.

- reference:

  The group every other group is compared against. Default
  [`reference_group()`](https://bhagesh-h.github.io/cyRAVEN/reference/reference_group.md).

- colors:

  Named list of colours; defaults to the package palette. See
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).
  Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

## Value

a character vector of colours named by level, or `NULL` when the labels
are not of a known kind.
