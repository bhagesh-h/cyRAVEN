# The cells no definition describes, and whether they look like granulocytes

A PBMC preparation from a septic patient carries low-density
granulocytes; a specification without a granulocyte definition leaves
them in the remainder ("Other CD45+") or lets them into a definition
that does not exclude them, and they stay in the CD45+ denominator of
every percentage. Per sample: the remainder's share of CD45+ cells and
its median log10 SSC-A beside the labelled cells'.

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
