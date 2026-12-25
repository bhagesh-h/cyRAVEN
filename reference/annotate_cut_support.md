# Say how many tested samples rest on a cut without a density minimum

A p-value does not show how the cuts behind it were placed. Where one
group has such cuts and the other has minima, a difference between the
groups can come from the placement: in an open technical control the
same cells gave naive CD4 T cells of 52 to 57% of CD4 T cells with a
CCR7 minimum and 0 to 5% without. The tests themselves are unchanged,
because in most open data sets the two kinds of cut agree.

## Usage

``` r
annotate_cut_support(gstats, freq, group_of)
```

## Arguments

- gstats:

  table from
  [`stats_group_comparison()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_group_comparison.md),
  or NULL.

- freq:

  frequency table with `cuts_without_minimum`.

- group_of:

  named vector, sample id to group.

## Value

`gstats` with `no_minimum_reference` and `no_minimum_comparison`,
samples of each group whose population rests on such a cut.
