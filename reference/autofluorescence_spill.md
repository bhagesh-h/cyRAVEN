# Markers that move with the extracted autofluorescence

Markers that move with the extracted autofluorescence

## Usage

``` r
autofluorescence_spill(
  reads,
  gates,
  pops,
  transforms,
  panel_of,
  cofactors,
  exclude = character(0),
  cores = 1L
)
```

## Arguments

- reads, gates, pops:

  see
  [`autofluorescence_levels()`](https://bhagesh-h.github.io/cyRAVEN/reference/autofluorescence_levels.md)

- transforms:

  transforms per panel

- panel_of:

  named vector, sample to panel

- cofactors:

  arcsinh cofactor per panel, used for the AF channel

- exclude:

  samples left out (controls, failed QC)

- cores:

  samples screened at once, by forking

## Value

list(pairs, per_sample), or NULL. `pairs` has one row per AF channel and
marker with the medians over samples and a verdict
