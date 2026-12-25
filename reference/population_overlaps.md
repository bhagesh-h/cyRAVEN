# Other lineages' definitions that claim a population's cells

`definition_overlaps.csv` lists, per sample, pairs of definitions with
no common ancestor that match the same cells. In brain, 77-92% of the
CD45-low microglia were above the CD3 cut, the run warned that T cells
and microglia overlapped, and `population_frequencies.csv` still
reported T cells at 36% of CD45+ as "quantified". This names, beside
each value, the competing definitions and the share of the population's
own events they also match.

## Usage

``` r
population_overlaps(freq, ovl)
```

## Arguments

- freq:

  frequency table with `sample_id`, `population`, `count`.

- ovl:

  `definition_overlaps.csv` rows, or NULL.

## Value

list(text = character per row, "B (45%)" joined with "; ", or "";
max_share = the largest share, 0 where none).
