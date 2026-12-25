# Turn `pair:` keys of a specification into conditions on derived channels

Called by
[`resolve_population_parents()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_population_parents.md).
Each `pair:` becomes the key
[`pair_key()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_key.md)
names, with direction `above` or `below`; the markers and signs of every
pair channel are kept in attribute `pairs`.

## Usage

``` r
translate_pair_conditions(spec)
```

## Arguments

- spec:

  population specification as read from YAML.

## Value

the specification with `pair:` keys replaced, attribute `pairs`.
