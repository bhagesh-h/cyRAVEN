# Lineage markers of competing definitions, read inside each population

See the header of `R/population-purity.R`. For each sample, declared
population P and lineage marker k of a definition competing with P: the
share of P's cells above k's cut, and whether
[`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md)
finds a minimum in k among P's cells.

## Usage

``` r
population_purity(pops, spec, controls = character(0), min_events = 200L)
```

## Arguments

- pops:

  per-sample scoring results (`scored$masks`, `tmat`, `thresholds`).

- spec:

  the resolved specification (attributes `cuts_across` honoured).

- controls:

  declared control sample ids; rows are kept and marked.

- min_events:

  fewest cells of P for the density-minimum test; below it
  `valley_inside` is NA. Default 200.

## Value

data.frame(sample_id, is_control, population, marker, claimed_by,
n_cells, pct_above_cut, valley_inside, valley_at), or NULL.
