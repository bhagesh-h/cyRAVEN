# Read cell labels produced by another tool

Reads a CSV with one row per cell: a sample identifier, the number of
the event in the sample's FCS file (1 = the first event stored in the
file) and a label. Column names are matched loosely, so most exported
tables can be used without editing.

## Usage

``` r
read_external_labels(
  path,
  sample_col = NULL,
  event_col = NULL,
  label_col = NULL
)
```

## Arguments

- path:

  CSV path

- sample_col, event_col, label_col:

  column names; NULL matches by convention

## Value

data.frame(sample_id, event_index, label)

## Details

The event number is required. Most tools subsample, so row *i* of one
table is not row *i* of another, and joining by position would mislabel
the cells.

## Examples

``` r
file <- tempfile(fileext = ".csv")
write.csv(
    data.frame(
        sample_id = "S01",
        event_index = 1:4,
        label = c("A", "A", "B", "B")
    ),
    file,
    row.names = FALSE
)
read_external_labels(file)
#> [12:21:25]   external labels: 4 cell(s), 2 label(s), 1 sample(s), from columns sample_id/event_index/label
#>   sample_id event_index label
#> 1       S01           1     A
#> 2       S01           2     A
#> 3       S01           3     B
#> 4       S01           4     B
```
