# What a mass cytometry channel's label names

Panels write the isotope into the label as well (`170Er_CD3`,
`CD3_170Er`) and often add the marker's other name (`197_CCR7`). The
isotope is removed, and a label that begins with a CD number is cut to
it.

## Usage

``` r
mass_target(desc)
```

## Arguments

- desc:

  `$PnS` values.

## Value

character vector, "" where the label names no target.
