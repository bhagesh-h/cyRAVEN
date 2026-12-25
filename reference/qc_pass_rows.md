# Rows a group comparison may use: real, QC-passing samples only

Drops unstained controls and staining-QC failures from a table before it
reaches a figure or a test.

## Usage

``` r
qc_pass_rows(d)
```

## Arguments

- d:

  A table carrying `is_control` and/or `qc_status`, whichever are
  present. Tables that carry neither (for example derived population
  ratios, which are already built only from passing rows) are returned
  unchanged.

## Value

`d` with disqualified rows removed.

## Details

Both columns are needed. Population scoring runs for every gated sample,
and the tables keep controls and failed samples. A sample whose staining
failed has `is_control = FALSE` and `qc_status = "failed"`; without the
second check it would enter every figure and test. `--include-qc-failed`
sets the `qc_status` of such a sample to `"pass"`.
