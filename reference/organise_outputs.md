# Move the files of a results folder into the layout

Files a rule covers are moved to
[`output_relpath()`](https://bhagesh-h.github.io/cyRAVEN/reference/output_relpath.md);
a file already there from an earlier run is replaced. Files no rule
covers (a log written beside the run, the user's own files) are left
where they are, and so are files older than `since`: a run killed before
it could move its files leaves them, and the next run should not present
them as its own. Folders emptied by the moves are removed.

## Usage

``` r
organise_outputs(outdir, only = NULL, since = NULL)
```

## Arguments

- outdir:

  the results folder.

- only:

  a flat subfolder to organise alone (`"explore"`), or NULL for the
  whole folder.

- since:

  move only files modified at or after this time, or NULL for all.

## Value

the flat paths moved, invisibly.
