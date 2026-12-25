# Attach absolute cell numbers to a per-sample abundance table

Multiplies the share of each population by the total yield of the
acquisition. Samples without a total keep their rows with NA, so the
relative and the absolute table have the same rows in the same order.

## Usage

``` r
attach_absolute_cells(ab, tc, share_col = "pct_of_gated")
```

## Arguments

- ab:

  Abundance table with sample_id and a share column.

- tc:

  Matched total counts from
  [`load_total_counts()`](https://bhagesh-h.github.io/cyRAVEN/reference/load_total_counts.md).

- share_col:

  Column holding the share, in percent.

## Value

`ab` with total_cells, cells_absolute and count_basis added.

## Details

`cells_absolute` is a separate column. The share is measured by this
pipeline, and the product also carries the error of the yield, which
comes from another instrument. A further column names the source of the
yield.

## Examples

``` r
set.seed(1)
x <- example_cohort()
counts <- data.frame(sample_id = x$samples$sample_id, total_cells = 5e6)
ab <- transform(x$freq, pct_of_gated = pct_of_cd45_pos)
head(attach_absolute_cells(ab, counts))
#>   sample_id   panel  population count pct_of_cd45_pos is_control qc_status
#> 1       S01 panel_1 CD4 T cells   559        35.11307      FALSE      pass
#> 2       S01 panel_1 CD8 T cells   277        17.39950      FALSE      pass
#> 3       S01 panel_1     B cells   224        14.07035      FALSE      pass
#> 4       S01 panel_1   Monocytes   383        24.05779      FALSE      pass
#> 5       S02 panel_1 CD4 T cells   348        21.32353      FALSE      pass
#> 6       S02 panel_1 CD8 T cells   336        20.58824      FALSE      pass
#>   pct_of_gated total_cells cells_absolute                           count_basis
#> 1     35.11307       5e+06      1755653.3 dual-platform: share x external total
#> 2     17.39950       5e+06       869974.9 dual-platform: share x external total
#> 3     14.07035       5e+06       703517.6 dual-platform: share x external total
#> 4     24.05779       5e+06      1202889.4 dual-platform: share x external total
#> 5     21.32353       5e+06      1066176.5 dual-platform: share x external total
#> 6     20.58824       5e+06      1029411.8 dual-platform: share x external total
```
