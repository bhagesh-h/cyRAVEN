# Cut a robust spread above (or below) the dominant mode

The conventional positivity rule, the centre of the negative population
plus k standard deviations, with robust estimates. The centre is the
dominant mode. Its spread is estimated twice and the smaller value is
used, since contamination only widens a spread:

## Usage

``` r
tail_threshold(x, k = 3.5, side = c("upper", "lower"), adjust = 2)
```

## Arguments

- x:

  transformed values.

- k:

  how many robust standard deviations from the mode. Default `3.5`.

- side:

  `"upper"` for a minority-positive marker, `"lower"` for a marker whose
  dominant mode is itself the positive population.

- adjust:

  kernel bandwidth multiplier. Default `2`.

## Value

the cut.

## Details

- the MAD of the half on the far side from the cut, mirrored about the
  mode, which a positive tail cannot widen;

- the half-width at half maximum of the mode on the cut side, converted
  to a standard deviation (HWHM / sqrt(2 ln 2)) after removing the
  variance of the kernel, which a second negative population on the far
  side cannot widen.

The second estimate is needed where the negative cells are two
populations with different background, such as monocytes and lymphocytes
in PBMC. On one PBMC cohort the MAD alone put the CD19 cut above every
cell in 3 of 30 samples. For a single normal negative population the two
estimates agree.

This is not the rule of openCyto's `gate_tail`, which cuts where the
slope of the density falls below a tolerance. On a normal negative mode
the two cuts are close. The slope rule depends on the units of the data
(with the default `tol`) and on the bandwidth, and was not adopted: on
the PBMC cohort it called 55% of one sample's cells Vd2+.
