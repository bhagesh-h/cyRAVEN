# Run the complete analysis

Reads the FCS files, gates them, counts the populations, calculates the
UMAP, compares the groups and writes tables, figures and `report.html`
to `opt$outdir`. If a run stops with an error, the report is still
written. It then shows the error and the results produced up to that
point.

## Usage

``` r
run_cyraven(opt)
```

## Arguments

- opt:

  Named list of options; anything omitted takes its command-line
  default. See build_option_list() for the full set.
