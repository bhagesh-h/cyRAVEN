# The conditions of one definition, as strings

`marker=direction` for each direct requirement, and one string for an
`any_of` group (it counts as one condition, as in the label depth). Used
to decide whether one definition is nested in another.

## Usage

``` r
definition_conditions(d)
```

## Arguments

- d:

  one resolved definition.

## Value

character vector.
