# The cells no definition describes, and whether they look like granulocytes

A PBMC preparation can contain low-density granulocytes. If the
configuration has no granulocyte definition, they are counted in the
remainder ("Other CD45+") or in a definition that does not exclude them,
and they are part of the CD45+ denominator of every percentage. The
table gives, per sample, the share of the remainder among CD45+ cells
and its median log10 SSC-A beside that of the labelled cells.

## Usage

``` r
unlabelled_cells_table(pops, gates)
```

## Arguments

- pops:

  per-sample scoring results (labels).

- gates:

  per-sample gate objects (scatter values, CD45+ mask).

## Value

data.frame, or NULL.
