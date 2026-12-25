# Seed the random stream for the rest of the calling function

The caller's stream comes back when that function ends, so a seeded step
cannot change which random numbers a later step draws. Both withr calls
are needed: `local_seed()` of withr 3.0.2 sets the seed but does not
restore the stream, `local_preserve_seed()` does.

## Usage

``` r
local_draws(seed, envir = parent.frame())
```

## Arguments

- seed:

  the seed.

- envir:

  frame of the calling function.

## Value

invisibly, `seed`.
