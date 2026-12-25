# Composite panel key for population x marker tables

fig_group_comparison() draws one panel per `population`. The intensity
of a marker is read within one population, so the panel here is the pair
of population and marker. fx_panel_key() does the same for the
functional blocks.

## Usage

``` r
mfi_panel_key(mfi)
```

## Arguments

- mfi:

  Per-sample x population x marker summary table.

## Value

`mfi` with the key in its `population` column.
