# Unstimulated wells declared in a sample sheet

Unstimulated wells declared in a sample sheet

## Usage

``` r
background_map(smap, samples)
```

## Arguments

- smap:

  sample sheet, with `sample_id` and `background_sample`.

- samples:

  sample ids in the run.

## Value

named character, sample id to the id of its background well (a
background well maps to itself); empty when none is declared. A
background that is not a sample of the run is dropped with a warning.
