# How far the main peak lies above zero signal

An upper tail gate takes the main peak as the negative population and
cuts 3.5 robust SDs above it. A negative population of compensated or
unmixed data includes zero signal. Where zero lies more than the same
3.5 SDs below the peak, the main peak is probably stained cells, and the
cut above it reports a marker most cells carry as nearly absent.

## Usage

``` r
main_peak_above_zero(x, zero = 0)
```

## Arguments

- x:

  transformed values within the parent gate.

- zero:

  the transformed value of zero signal; no result unless finite.

## Value

`c(peak, sd)`: the position of the main peak, and its distance from zero
in robust SDs of its lower half; NA where not measurable.

## Details

Checked on open data: the markers left out of eleven FMO tubes (mouse
spleen, spectral) had peaks 0.8 SDs below to 0.1 above zero. In a
technical control measured in 18 batches, naive cells were 52 to 57% of
CD4 T cells where CCR7 had a minimum; in most of the runs where it had
none and they came out at 0 to 5%, the CCR7 peak was 3.5 to 19 SDs above
zero. Dim staining is missed: other runs of that control had peaks at
0.7 to 1.9, and CD86, 64% positive against its FMO, was at 1.5.
Autofluorescence can also lift a negative peak: CD107a in an open
conventional ICS set was at 3.9. The result is therefore a warning; it
never moves a cut.
