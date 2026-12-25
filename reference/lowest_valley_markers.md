# Markers whose cut on all cells chooses between two valleys by a reference

A marker with three modes (negative, intermediate, bright) has two
valleys, and the intermediate cells can belong to either side. For every
marker that defines a population as positive at the scope of all cells
(a condition `above`, not cut within a `parent:`), the valley next to
the negative mode and the deepest one are both found, and
[`valley_by_reference()`](https://bhagesh-h.github.io/cyRAVEN/reference/valley_by_reference.md)
picks one by the cells the configuration places outside every population
positive for the marker. Cuts within a parent split a population into
subsets and keep the deepest valley, and so do markers with a `bright:`
or `intermediate:` level, whose levels need both valleys.

## Usage

``` r
lowest_valley_markers(spec)
```

## Arguments

- spec:

  resolved specification (attribute `cut_scope`).

## Value

character vector of marker names.

## Details

The rule was set on mass cytometry (CD66 in an open whole-blood set) and
runs on every platform. On fluorescence it changes almost nothing: on
the final runs of six open fluorescence setups the valley next to the
negative mode and the deepest one were the same cut for 201 of 202 such
markers and samples. The one difference was CD123 in a PBMC sample,
where the lower cut was a minimum below the weak bright mode (3.61, 1.6%
positive) and the other search ended on a tail gate (1.01, 17%).
