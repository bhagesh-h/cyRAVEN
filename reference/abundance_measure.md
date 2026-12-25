# Choose the abundance measure for the group tests

The frequency table holds three measures:

## Usage

``` r
abundance_measure(freq, prefer = c("auto", "absolute", "frequency"))
```

## Arguments

- freq:

  Population frequency table, one row per sample x population.

- prefer:

  Preferred choice; auto picks the best available. Default
  `c("auto", "absolute", "frequency")`.

## Value

a list: `col` (the column of `freq` to use), `label` (its axis label),
`absolute` (`TRUE` for cells per microlitre) and `caveat` (a sentence to
print with the figure, or `NULL`).

## Details

- `count`, the number of events. It depends on the acquisition time and
  on `--max-events-per-file` and cannot be compared between samples.

- `pct_of_cd45_pos`, the share of CD45+ cells. It can be compared, but
  the shares sum to 100%, so an increase of one population lowers the
  others.

- `cells_per_ul`, the concentration. It is independent for each
  population and needs `wbc_per_ul`.

The concentration is used where it is available, the share otherwise.
The axis label and the note on compositional data are returned with the
choice.

## Examples

``` r
set.seed(1)
x <- example_cohort()
abundance_measure(x$freq)
#> $col
#> [1] "pct_of_cd45_pos"
#> 
#> $label
#> [1] "% of CD45+"
#> 
#> $absolute
#> [1] FALSE
#> 
#> $caveat
#> [1] "Percentages depend on each other: one population can fall only because another one rises."
#> 
```
