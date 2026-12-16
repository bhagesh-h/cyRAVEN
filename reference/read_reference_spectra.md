# Read AutoSpectral's reference spectra for one cytometer

Read AutoSpectral's reference spectra for one cytometer

## Usage

``` r
read_reference_spectra(dir = NULL, cytometer = NA_character_)
```

## Arguments

- dir:

  directory holding `fluorophore_database.csv` and
  `<instrument>_spectral_reference_library.csv`; NULL looks in
  AutoSpectral's installed extdata, then in the folder named by the
  environment variable `CYRAVEN_REFERENCE_SPECTRA`, which the container
  images set to their copy

- cytometer:

  the files' `$CYT`, e.g. `LE-ID7000E`

## Value

list(db, spectra = matrix fluorophore x detector, instrument), or a list
with `reason` when nothing usable was found
