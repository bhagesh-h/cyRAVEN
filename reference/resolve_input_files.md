# Resolve the input file list and report what was skipped

A file whose name contains ".fcs" but does not match the pattern, such
as "sample.fcs copy" or "sample.fcs.bak", is named in a warning together
with the option that includes it. Otherwise part of a cohort could be
missing without a message.

## Usage

``` r
resolve_input_files(opt)
```

## Arguments

- opt:

  Named list of options. See build_option_list() for the full set.

## Value

a character vector of file paths; an error when there are none.
