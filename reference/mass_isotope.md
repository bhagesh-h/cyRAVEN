# The isotope a channel measures, written as element and mass ("Yb176")

Reads `Yb176Di`, `(Yb176)Dd`, `X.Yb176.Di` (the same after R made the
name valid), `Yb176` and `176Yb`, and the names of the first CyTOF
software, `Ir(190.960)-Dual`, which give the exact mass (the nominal
mass is its rounded value). A channel that software summed over several
isotopes, `Cd(110,111,112,114)`, reads as `Cd110_114`. Without these, an
open bone-marrow file showed no isotope at all: its DNA channels were
not found and debris and doublets stayed in.

## Usage

``` r
mass_isotope(x, strict = FALSE)
```

## Arguments

- x:

  channel names.

- strict:

  TRUE to accept only names with an acquisition suffix (`Di`, `Dd`) or
  in the first software's form.

## Value

character vector, NA where the name is no isotope.
