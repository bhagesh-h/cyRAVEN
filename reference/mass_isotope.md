# The isotope a channel measures, written as element and mass ("Yb176")

Reads `Yb176Di`, `(Yb176)Dd`, `X.Yb176.Di` (the same after R made the
name valid), `Yb176` and `176Yb`.

## Usage

``` r
mass_isotope(x, strict = FALSE)
```

## Arguments

- x:

  channel names.

- strict:

  TRUE to accept only names with the `Di`/`Dd` suffix.

## Value

character vector, NA where the name is no isotope.
