# Marker shifts of one flagged sample

Top: one row per marker pair. The large dot is this sample, the small
grey dots are the panel's other samples. The position is the median of
the receiver in the cells brightest for the source, minus its median in
cells negative for the source, in standard deviations of the negatives.
With right compensation it is 0. The white band is within 2 standard
deviations, CompensAID's limit (an index of 1).

## Usage

``` r
fig_unmixing_sample(
  v,
  sample,
  pops,
  gates,
  outfile,
  max_pairs = 8L,
  max_detail = 3L,
  reason = NULL,
  dpi = 200,
  colors = fcs_colors(),
  sep = separation_word(NULL)
)
```

## Arguments

- v:

  result of
  [`sample_unmixing_verdict()`](https://bhagesh-h.github.io/cyRAVEN/reference/sample_unmixing_verdict.md)

- sample:

  sample id

- pops, gates:

  per-sample scoring results and gate objects

- outfile:

  PNG to write

- max_pairs:

  most pairs listed

- max_detail:

  most pairs shown with their distributions

- reason:

  text for the subtitle, such as the sample's verdict

- dpi:

  resolution

- colors:

  palette from
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md)

- sep:

  the word for what was done to the data: "unmixing", "compensation" or
  "compensation or unmixing"

## Value

the plot, invisibly, or NULL when no pair can be compared

## Details

Below, the three pairs that deviate most: the distribution of the
receiver in cells negative for the source and in dim, middle and bright
positives, in this sample and in the one closest to the panel's median.
The bright ones are the brightest segment of
[`ssi_pair()`](https://bhagesh-h.github.io/cyRAVEN/reference/ssi_pair.md),
the cells the upper panel is measured on; the other positives are halved
into dim and middle. With right compensation the four stand above each
other. A row of them stepping to the left means too much was subtracted.
Stepping to the right means too little was. A second, separate hump is
usually a cell type that carries both markers, not an error.

The layout follows what others found readable: one mismatch number in
units of the negatives' spread (Bhowmick and others, 2023,
ImmunoHorizons 7:819), steps of source brightness (CompensAID; Olsman
and others, 2026, Cytometry A 109:124) and a reference line for perfect
compensation (AutoSpill; Roca and others, 2021, Nature Communications
12:2890).

The pairs are the sample-specific ones of
[`sample_unmixing_verdict()`](https://bhagesh-h.github.io/cyRAVEN/reference/sample_unmixing_verdict.md),
furthest first. A sample without any, drawn because its matrix was
flagged, shows the pairs that deviate most.

## Examples

``` r
set.seed(1)
x <- example_cohort()
# in S03, 3% of CD8 is left in CD19 and CD14, and 3% of CD4 in CD38
p <- x$pops$S03$tmat
linear <- function(m) x$transform$inv(p[, m], m)
for (pair in list(c("CD8", "CD19"), c("CD8", "CD14"), c("CD4", "CD38"))) {
    y <- linear(pair[2]) + 0.03 * linear(pair[1])
    x$pops$S03$tmat[, pair[2]] <- x$transform$fn(y, pair[2])
}
r <- run_residual_spillover_report(
    x$pops,
    x$gates,
    list(panel_1 = x$transform),
    x$panel_of
)
out <- tempfile(fileext = ".png")
fig_unmixing_sample(
    sample_unmixing_verdict(r$per_sample),
    "S03",
    x$pops,
    x$gates,
    out,
    dpi = 100
)
#> [12:20:26] [fig] wrote /tmp/RtmpBfYHbu/file1b1d70bd34d0.png
file.exists(out)
#> [1] TRUE
```
