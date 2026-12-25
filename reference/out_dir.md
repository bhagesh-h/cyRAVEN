# A folder of the results folder that holds files of one format

For a folder whose files all have one format (`gating_qc/` of PNG pages,
`declared_gates/` of XML), or that another program reads as it is
(`catalyst/<panel>/`): its place in the layout during a run, as
[`out_file()`](https://bhagesh-h.github.io/cyRAVEN/reference/out_file.md)
would place a file of that format in it. The folder is not created.

## Usage

``` r
out_dir(..., format = NULL)
```

## Arguments

- ...:

  path components of the flat folder, as for
  [`file.path()`](https://rdrr.io/r/base/file.path.html).

- format:

  the extension of its files, or NULL for a bundle folder.

## Value

the folder's path.
