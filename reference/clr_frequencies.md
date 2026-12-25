# Zero-safe centred log-ratio of each sample's population composition

Rare subsets often have no cell in a small sample, and the logarithm of
zero is not defined. Each zero is therefore replaced by a small delta
and the other parts are scaled down so that the total is kept
(multiplicative replacement, Martin-Fernandez et al. 2003). Delta is 65%
of the detection limit, which is one event in the parent of the sample,
`100 / n_parent_events` percent. In a table without `n_parent_events`,
delta is 65% of the smallest non-zero part.

## Usage

``` r
clr_frequencies(
  freq,
  value_col = "pct_of_cd45_pos",
  populations = NULL,
  delta_frac = 0.65
)
```

## Arguments

- freq:

  population_frequencies table

- value_col:

  the compositional column (percentages)

- populations:

  optional restriction to a closed set; defaults to every population
  present, the right closure when they partition CD45+, as the table
  from
  [`exclusive_label_frequencies()`](https://bhagesh-h.github.io/cyRAVEN/reference/exclusive_label_frequencies.md)
  does

- delta_frac:

  Fraction of the detection limit used to replace zeros. Default `0.65`.

## Value

`freq` plus a `clr` column, or NULL

## Details

The geometric mean is taken within each sample, because the shares of
one sample sum to 100.

## Examples

``` r
set.seed(1)
x <- example_cohort()
head(clr_frequencies(x$freq))
#>   sample_id   panel  population count pct_of_cd45_pos is_control qc_status
#> 1       S01 panel_1 CD4 T cells   559        35.11307      FALSE      pass
#> 2       S01 panel_1 CD8 T cells   277        17.39950      FALSE      pass
#> 3       S01 panel_1     B cells   224        14.07035      FALSE      pass
#> 4       S01 panel_1   Monocytes   383        24.05779      FALSE      pass
#> 5       S02 panel_1 CD4 T cells   348        21.32353      FALSE      pass
#> 6       S02 panel_1 CD8 T cells   336        20.58824      FALSE      pass
#>           clr
#> 1  0.49868747
#> 2 -0.20344450
#> 3 -0.41581595
#> 4  0.12057298
#> 5  0.02220272
#> 6 -0.01288860
```
