# Is this a mass cytometry file

Recognised by FCS 3.2 `$PnTYPE` "Mass", by `$CYT`, or by at least three
channels named as a metal isotope with the `Di`/`Dd` suffix the
acquisition software writes.

## Usage

``` r
is_mass_cytometry(nm, kw = list())
```

## Arguments

- nm:

  `$PnN` values.

- kw:

  keyword list.

## Value

TRUE or FALSE, with the number of isotope channels as attribute
`isotopes`.
