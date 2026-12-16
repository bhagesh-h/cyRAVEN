# Is a channel an extracted autofluorescence or unmixing channel

Spectral unmixing writes extracted autofluorescence back as extra
channels, named `[AF color 2]` on the Sony ID7000 or `AF` elsewhere.
Alexa Fluor stains share the prefix: `AF488-A` and `AF700-A` are Alexa
Fluor 488 and 700, real stains. So `AF` counts only as a whole word
(followed by a space, `.`, `_`, `-` or the end), never when a wavelength
of three digits follows it, as in `AF 700-A`. A looser `^AF` would drop
real markers without an error. Names are also recognised as
`alter.names` writes them: `AF.A`, and `X.AF.color.2..A` for
`[AF color 2]-A`.

## Usage

``` r
is_autofluorescence_channel(x)
```

## Arguments

- x:

  Character vector of channel or marker names.

## Value

Logical vector the length of `x`.
