# Each sample's composition by exclusive label

Every CD45+ cell has one label from
[`score_populations()`](https://bhagesh-h.github.io/cyRAVEN/reference/score_populations.md):
the most specific population it matches, or the remainder. Counted per
sample, the labels partition the parent, which a compositional analysis
needs. The gates of the declared populations overlap and are nested, so
their counts do not.

## Usage

``` r
exclusive_label_frequencies(pops, gates, verdicts = NULL, panel_of = NULL)
```

## Arguments

- pops:

  per-sample scored populations, each with `scored$labels`.

- gates:

  per-sample gate results, each with `masks$cd45_pos`.

- verdicts:

  per-sample staining verdicts, for `is_control` and `qc_status`.

- panel_of:

  named character, sample id to panel.

## Value

data.frame with `sample_id`, `panel`, `population` (the label), `count`,
`pct_of_cd45_pos`, `is_control` and `qc_status`, every label seen in the
run present for every sample (zero where absent), or NULL.

## Examples

``` r
set.seed(1)
x <- example_cohort()
head(exclusive_label_frequencies(x$pops, x$gates, x$verdicts, x$panel_of))
#>   sample_id   panel  population count pct_of_cd45_pos n_parent_events
#> 1       S01 panel_1     B cells   224       14.070352            1592
#> 2       S01 panel_1 CD4 T cells   559       35.113065            1592
#> 3       S01 panel_1 CD8 T cells   277       17.399497            1592
#> 4       S01 panel_1   Monocytes   383       24.057789            1592
#> 5       S01 panel_1 Other CD45+   149        9.359296            1592
#> 6       S02 panel_1     B cells   230       14.093137            1632
#>   is_control qc_status
#> 1      FALSE      pass
#> 2      FALSE      pass
#> 3      FALSE      pass
#> 4      FALSE      pass
#> 5      FALSE      pass
#> 6      FALSE      pass
```
