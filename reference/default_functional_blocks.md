# Default functional marker blocks

The scope of a block is a rule, so a population added in the config is
scored under the right blocks:

## Usage

``` r
default_functional_blocks()
```

## Value

a named list of blocks. Each is a list with `markers` and the
populations they are read in, given by `require`, `populations` or
`exclude`.

## Details

- `exclude`: populations to leave out;

- `require`: only populations whose definition needs this marker
  "above".

The default blocks are:

- exhaustion (LAG-3, TIM-3, PD-1, CTLA-4): every population except the
  three monocyte subsets;

- homing (CCR5, CCR9, CXCR3): CD3+ populations;

- activation (CD69, HLA-DR, CD25, CD57, CD38): CD3+ populations;

- monocyte (HLA-DR, BTN2A2, BTN3A1/2/3): the three monocyte subsets.

## Examples

``` r
str(default_functional_blocks())
#> List of 5
#>  $ exhaustion:List of 2
#>   ..$ markers: chr [1:4] "LAG-3" "TIM-3" "PD-1" "CTLA-4"
#>   ..$ exclude: chr [1:3] "CD14 pos" "CD16 pos" "CD14 int CD16 int"
#>  $ homing    :List of 2
#>   ..$ markers: chr [1:3] "CCR5" "CCR9" "CXCR3"
#>   ..$ require: chr "CD3"
#>  $ activation:List of 2
#>   ..$ markers: chr [1:5] "CD69" "HLA-DR" "CD25" "CD57" ...
#>   ..$ require: chr "CD3"
#>  $ monocyte  :List of 2
#>   ..$ markers    : chr [1:3] "HLA-DR" "BTN2A2" "BTN3A1/2/3"
#>   ..$ populations: chr [1:3] "CD14 pos" "CD16 pos" "CD14 int CD16 int"
#>  $ cytokine  :List of 2
#>   ..$ markers: chr [1:6] "IFNg" "TNF" "IL-17a" "Granzyme B" ...
#>   ..$ exclude: chr [1:3] "CD14 pos" "CD16 pos" "CD14 int CD16 int"
```
