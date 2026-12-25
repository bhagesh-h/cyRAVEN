# Default population definitions

Each population is a list of (marker, direction) requirements, with the
direction "above", "below" or "intermediate", evaluated against the
thresholds within the CD45+ parent. Populations are added or changed in
the YAML config. A population whose markers are not in the panel is
reported as unavailable.

## Usage

``` r
default_population_spec()
```

## Value

a named list with one entry per population: the state required of each
marker (`"above"`, `"below"`, `"intermediate"`), with the conditions of
a parent population filled in.

## Details

The list follows a written gating strategy with 15 populations.
Dendritic cells, double-negative T cells and NKT cells are not part of
it. `lineage` marks the three monocyte subsets, which have their own
functional markers.

The CD25 and CD127 cuts of the regulatory T cells are derived within the
CD3+ CD4+ T cells (`parent:`). A CD25 cut over all leukocytes also
includes activated conventional T cells. The consensus gate is CD25+
CD127lo within CD4+ T cells (Santegoets et al. 2015; Liu et al. 2006;
Seddiki et al. 2006).

## Examples

``` r
names(default_population_spec())
#>  [1] "CD14 pos"                         "CD16 pos"                        
#>  [3] "CD14 int CD16 int"                "CD3 pos"                         
#>  [5] "CD3 pos CD4 pos"                  "CD3 pos CD4 pos CD127 lo CD25 hi"
#>  [7] "CD3 pos CD4 pos Vd1 pos"          "CD3 pos CD4 pos Vd2 pos"         
#>  [9] "CD3 pos CD8 pos"                  "CD3 pos CD8 pos Vd1 pos"         
#> [11] "CD3 pos CD8 pos Vd2 pos"          "CD3 pos Vd1 pos"                 
#> [13] "CD3 pos Vd2 pos"                  "CD56 pos NKG2D pos"              
#> [15] "CD19 pos"                        
default_population_spec()[[1]]
#> $CD14
#> [1] "above"
#> 
```
