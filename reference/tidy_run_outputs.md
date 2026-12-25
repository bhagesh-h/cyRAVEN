# Remove the files an earlier run wrote that this run did not write again

A results folder reused by a rerun kept every file the new run did not
write: on an open data set, a list of refused controls from an earlier
run still named a control that the new run accepted. Each run records
the files it wrote in `run_outputs.txt` (files under `outdir` modified
since the run started). After a completed run, files from the previous
list that were not written again are removed, with empty folders left by
them. Files that no run listed (inputs, the user's own files, a log
written by a wrapper before the run) are never touched. After a failed
run nothing is removed and the previous list is kept in the new one, so
the next completed run removes them.

## Usage

``` r
tidy_run_outputs(
  outdir,
  started,
  previous = character(0),
  completed = TRUE,
  list_file = "run_outputs.txt"
)
```

## Arguments

- outdir:

  the results folder.

- started:

  the run's start time.

- previous:

  relative paths listed by the previous run, read before this run wrote
  anything (see
  [`read_run_outputs()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_run_outputs.md)).

- completed:

  whether the run completed.

- list_file:

  name of the list in `outdir`.

## Value

the relative paths removed, invisibly.
