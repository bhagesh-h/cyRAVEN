# Attach external labels to the embedding cell table

Reports the overlap rather than assuming it. A join that matched a
handful of cells is the normal consequence of two tools having
subsampled differently, and it has to be visible before anything is
fitted to the result.

## Usage

``` r
join_external_labels(cells, labels)
```

## Arguments

- cells:

  embedding cell table with sample_id and file_event (or event_index)

- labels:

  the table from
  [`read_external_labels()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_external_labels.md)

## Value

`cells` with an `external_label` column, or NULL when nothing matched

## Details

Joins on `file_event`, the event's number in the FCS file, which
survives `--max-events-per-file`, margin-event removal and event
cleaning. A table without `file_event` (written by an older version)
falls back to `event_index`, the row in the run's event matrix, which
matches the file only when nothing was subsampled or removed.

## Examples

``` r
set.seed(1)
x <- example_cohort()
labels <- data.frame(
    sample_id = x$cells$sample_id,
    event_index = x$cells$event_index,
    label = ifelse(x$cells$CD19 > 2, "B cluster", "rest")
)
cells <- join_external_labels(x$cells, labels)
#> [12:20:47]   external labels matched 12919 of 12919 embedded cell(s) (100%)
table(cells$population_label, cells$external_label)
#>              
#>               B cluster rest
#>   B cells          1859    0
#>   CD4 T cells         0 3547
#>   CD8 T cells         0 2708
#>   Monocytes           0 3368
#>   Other CD45+         0 1437
```
