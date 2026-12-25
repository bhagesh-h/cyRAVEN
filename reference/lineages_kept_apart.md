# Marker pairs the configuration keeps apart

Two markers A and B are kept apart when all of these hold:

## Usage

``` r
lineages_kept_apart(spec)
```

## Arguments

- spec:

  resolved specification.

## Value

a two-column character matrix (a, b), one row per pair; zero rows when
there is none.

## Details

- one population needs A above and B below, and another B above and A
  below, both cut on all cells (T cells CD3+ CD19-, B cells CD19+ CD3-);

- the two populations descend from different top-level populations;

- no population needs both markers above;

- no definition needs one of the two above and leaves the other free.

Subsets of one lineage are not kept apart: CD4+ CD8+ thymocytes are
cells. The same holds for markers that split subsets, such as CD19 and
CD27, because memory B cells are CD19+ CD27+. CD14 and HLA-DR are not
kept apart either: most classical monocytes are HLA-DR+ (91 to 99.5% of
them in the open PBMC sets), and monocytic MDSC are the CD14+ cells with
low HLA-DR (Bronte et al. 2016, doi:10.1038/ncomms12150).
