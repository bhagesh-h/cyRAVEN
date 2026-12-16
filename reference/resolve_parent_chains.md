# Merge `parent:` conditions into each child (see [`resolve_population_parents()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_population_parents.md))

Merge `parent:` conditions into each child (see
[`resolve_population_parents()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_population_parents.md))

## Usage

``` r
resolve_parent_chains(spec)
```

## Arguments

- spec:

  population specification without `label:` or `cuts_across:` keys.

## Value

the resolved specification with attributes `cut_scope`, `parents` and
`any_of_owner` (for each population carrying an any_of group, the
population that declared it, whose cuts it is evaluated with).
