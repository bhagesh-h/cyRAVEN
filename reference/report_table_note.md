# One line saying what a table contains

The lines are written by hand, because the column names do not say what
a table is for. Keep them short: one fact per sentence, in words that
need no other documentation.

## Usage

``` r
report_table_note(file)
```

## Arguments

- file:

  table file name, with or without a directory.

## Value

A single string, or "" when the table is not known.

## Details

A run with several marker panels writes
`group_comparison_stats_<panel>.csv`, so a name that is not found is
looked up again without its last part. An unknown table gets no line.
