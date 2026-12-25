# Write the HTML report of a run

Shows the outputs in the order in which they should be read, since a
problem in one step affects the later ones. Sections without files are
left out.

## Usage

``` r
write_run_report(
  outdir,
  opt = NULL,
  verdicts = NULL,
  failure = NULL,
  images = NULL
)
```

## Arguments

- outdir:

  the results directory, which is also where the report is written

- opt:

  parsed options, used for the header

- verdicts:

  per-sample staining verdicts, used for the summary banner

- failure:

  a condition or message; when given, the report is written as the
  record of a failed run rather than a completed one.

- images:

  "embed" to carry every figure inside the file (the default), or "link"
  to reference the PNGs beside it, which makes a report of a few
  megabytes that shows its figures only while it stays in the results
  directory. Defaults to `opt$report_images`, then to
  `getOption("cyRAVEN.report_images", "embed")`.

## Value

the path, invisibly, or NULL when there is nothing to report

## Details

The file is self-contained: figures are embedded at full resolution as
data URIs and tables as JSON, so the report can be moved or sent on its
own. Figures can be zoomed and downloaded. Tables can be searched,
sorted, paged and exported to CSV.

When `failure` is supplied, the report describes a run that stopped
early. A section with the diagnosis comes first, followed by every
output written before the failure.

## Examples

``` r
set.seed(1)
x <- example_cohort()
dir <- tempfile("results")
dir.create(dir)
write.csv(
    x$freq,
    file.path(dir, "population_frequencies.csv"),
    row.names = FALSE
)
fig_population_frequencies(
    x$freq,
    file.path(dir, "population_frequencies.png"),
    dpi = 100
)
#> [12:23:09] [fig] wrote /tmp/RtmpBfYHbu/results1b1df3d530d/population_frequencies.png (4 populations, 1 groups, y = pct_of_cd45_pos)
write_run_report(dir)
#> [12:23:09] wrote report.html (2 numbered section(s), 1 figure(s) embedded and 1 table(s) embedded, 0.1 MB, self-contained: it references no other file)
list.files(dir)
#> [1] "population_frequencies.csv" "population_frequencies.png"
#> [3] "report.html"               
```
