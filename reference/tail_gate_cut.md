# The tail gate of a marker with no density minimum, where it can be placed

The cut lies above the dominant mode, as in openCyto by default, and
never below zero. It is used only when less than 60% of the parent lies
above it, because a larger share means that the dominant mode was not a
negative one. A cut with no cell above it is a valid result: a viability
dye in a sample without dead cells, for example.

## Usage

``` r
tail_gate_cut(x, floor = -Inf, side = c("upper", "lower"))
```

## Arguments

- x:

  transformed values within the parent gate.

- floor:

  the transformed value of zero signal, `-Inf` for scatter.

- side:

  `"upper"` (default), or `"lower"` where the analyst has declared the
  dominant mode positive; the cut is then the mode minus 3.5 SD and must
  leave over 40% of the parent above it.

## Value

the cut, or NA where no tail gate can be placed.

## Details

The side is not guessed. A single mode does not show whether it is the
negative or the positive population, and its distance from zero does not
either, because autofluorescence and spillover spreading move a negative
mode above zero. A version that cut below modes far from zero did so 17
times in two runs on one whole-blood cohort, and was wrong every time it
could be checked against manual gating. A marker carried by most of its
parent therefore gets a cut above its mode that is flagged
`needs_review`, unless the configuration declares the other side with
`thresholds: <marker>: {tail: lower}`, like openCyto's `side` argument.
A control, a fixed cut, or a `parent:` in which the marker separates are
the alternatives.
