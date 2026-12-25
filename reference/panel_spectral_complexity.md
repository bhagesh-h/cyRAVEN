# Expected spreading from the panel's reference spectra

Maps each marker's channel to a fluorochrome, takes that fluorochrome's
reference spectrum for the files' cytometer, and computes the
similarity, hotspot and complexity index AutoSpectral computes.

## Usage

``` r
panel_spectral_complexity(channels, markers, descs = NULL, ref)
```

## Arguments

- channels:

  `$PnN` of the marker channels

- markers:

  marker names, same length

- descs:

  `$PnS` of the same channels, or NULL

- ref:

  output of
  [`read_reference_spectra()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_reference_spectra.md)

## Value

list(pairs, unmatched, condition_number, instrument, n_matched), or
list(reason) when fewer than two fluorochromes match

## Examples

``` r
# invented spectra; `dir` can also be a copy of AutoSpectral's library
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
r <- panel_spectral_complexity(
    c("APC-A", "AF700-A", "PE-A"),
    c("CD19", "CD8", "CD3"),
    ref = ref
)
r$pairs
#>   marker_a   fluorophore_a marker_b   fluorophore_b cosine_similarity hotspot
#> 1     CD19             APC      CD8 Alexa Fluor 700            0.7392  1.2766
#> 2     CD19             APC      CD3              PE            0.0000  0.0000
#> 3      CD8 Alexa Fluor 700      CD3              PE            0.0000  0.0000
r$condition_number
#> [1] 2.6
```
