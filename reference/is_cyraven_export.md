# Which files an earlier run wrote, found below the input folder

Results often lie inside the data folder, and every run writes FCS
files. With `--recursive` the next run would read them as further
samples. A file counts as an export when it lies in `filtered_fcs/`,
`catalyst/` or `flowjo/` beside a `run_manifest.txt`. Only folders below
`dir` are looked at, so an export folder given as `--dir` itself is
read.

## Usage

``` r
is_cyraven_export(files, dir)
```

## Arguments

- files:

  paths of the files found

- dir:

  the `--dir` folder

## Value

logical vector, one per file
