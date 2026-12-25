# Write a sample-sheet template covering every input file

Every reserved column is written. The identifiers taken from the file
names are filled in and the other columns are blank. Blank columns are
ignored, so they can stay in the sheet or be deleted.

## Usage

``` r
write_samplesheet_template(
  fcs_files,
  path,
  sample_ids = NULL,
  populations = character(0)
)
```

## Arguments

- fcs_files:

  The fcs files.

- path:

  File path to write.

- sample_ids:

  Optional identifiers; derived from the filenames otherwise.

- populations:

  Optional population names; one `count.` column each.

## Value

invisibly, the template as a data.frame.

## Details

`count.<Population>` columns are written only for populations named by
the caller. Without any, one example header is written as a comment to
show the format.
