# Agreement of cyRAVEN's percentages with manual gating

Agreement of cyRAVEN's percentages with manual gating

## Usage

``` r
manual_agreement(
  freq,
  manual,
  parents = c("CD45+", "CD45 pos", "CD45pos", "leukocytes")
)
```

## Arguments

- freq:

  population_frequencies table.

- manual:

  result of
  [`read_manual_frequencies()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_manual_frequencies.md).

- parents:

  parent names that mean CD45+ in the manual table.

## Value

list(populations, samples, unmatched), data.frames.
