# Folders a run writes into, and where each goes

`mode` says how a folder's files are placed:

- `"grouped"`: `<step>/<format>/<folder>/<file>`, a set of files kept
  together inside a step (one figure per sample, say);

- `"own"`: `<step>/<format>/<file>`, a folder that is a step of its own;

- `"bundle"`: `<step>/<folder>/...` unchanged inside, for a folder that
  another program reads as it is (CATALYST, Spectre, cyCONDOR, FlowJo).

## Usage

``` r
output_dir_rules()
```

## Value

data.frame of `dir`, `step`, `mode`.
