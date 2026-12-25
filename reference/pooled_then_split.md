# A figure and its split-out variants, pooled one first

The order does not depend on the locale: many locales ignore punctuation
when sorting and would put "umap_markers_d0.png" before
"umap_markers.png". The split figures are ordered by the number in their
suffix, so d10 follows d7.

## Usage

``` r
pooled_then_split(outdir, stem, suffix = "_[A-Za-z0-9]+")
```

## Arguments

- outdir:

  the results directory.

- stem:

  filename stem, e.g. "umap_markers".

- suffix:

  regex for the split variants' suffix, after the stem and any
  `_panel_N`. Defaults to any single alphanumeric run.

## Value

filenames present in `outdir`: pooled first, then the split ones.
