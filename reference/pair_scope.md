# Where a pair channel is cut: on the CD45+ cells, or within one parent

A channel has one direction per sample, so every population using it
must cut it in the same place; otherwise the specification is refused.

## Usage

``` r
pair_scope(k, spec)
```

## Arguments

- k:

  pair channel name.

- spec:

  the resolved specification.

## Value

the parent population's name, or NA for the CD45+ cells.
