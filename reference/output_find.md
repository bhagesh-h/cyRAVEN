# Find a file of a results folder, moved into the layout or not

Find a file of a results folder, moved into the layout or not

## Usage

``` r
output_find(outdir, rel)
```

## Arguments

- outdir:

  the results folder.

- rel:

  flat relative paths, as the steps write them.

## Value

relative paths that exist on disk: the layout's when that file is there,
otherwise `rel` unchanged (which may not exist).
