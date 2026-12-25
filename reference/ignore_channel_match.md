# Do these marker symbols match any ignore pattern

Each pattern is matched against the whole name, without regard to case.
Patterns may contain `*`: `*AF color*` matches the autofluorescence
channels, and `CD16` matches CD16 and not CD161.

## Usage

``` r
ignore_channel_match(sym, patterns)
```

## Arguments

- sym:

  Character vector of resolved marker symbols.

- patterns:

  Character vector of patterns, or NULL.

## Value

Logical vector the length of `sym`.
