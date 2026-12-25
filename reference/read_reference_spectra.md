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

## Examples

``` r
# the folder layout of AutoSpectral's library, with invented spectra
dir <- tempfile("library")
dir.create(dir)
write.csv(
    data.frame(
        fluorophore = c("APC", "Alexa Fluor 700", "PE"),
        synonym1 = c("", "AF700", "")
    ),
    file.path(dir, "fluorophore_database.csv"),
    row.names = FALSE
)
spectra <- data.frame(
    c("APC", "Alexa Fluor 700", "PE"),
    c(0, 0, 1),
    c(1, 0.3, 0),
    c(0.6, 1, 0)
)
names(spectra) <- c("", "CH1-A", "CH2-A", "CH3-A")
write.csv(
    spectra,
    file.path(dir, "ID7000_spectral_reference_library.csv"),
    row.names = FALSE
)
ref <- read_reference_spectra(dir, "ID7000")
ref$spectra
#>                 CH1-A CH2-A CH3-A
#> APC                 0   1.0   0.6
#> Alexa Fluor 700     0   0.3   1.0
#> PE                  1   0.0   0.0
```
