# Read manual gating frequencies

Read manual gating frequencies

## Usage

``` r
read_manual_frequencies(path, map_path = NULL)
```

## Arguments

- path:

  CSV with columns `sample_id`, `population`, `percent`, `parent`.

- map_path:

  optional CSV with `manual_population`, `cyraven_population`; without
  it a manual population is used only if its name equals a cyRAVEN
  population exactly.

## Value

data.frame with `sample_id`, `manual_population`, `population`,
`percent`, `parent`.
