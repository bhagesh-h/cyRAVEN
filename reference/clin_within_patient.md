# Association between two measurements repeated within patients

The within-subject correlation of Bland and Altman (1995, BMJ 310:446),
known as the repeated-measures correlation (Bakdash and Marusich 2017,
Front Psychol 8:456,
[doi:10.3389/fpsyg.2017.00456](https://doi.org/10.3389/fpsyg.2017.00456)
): each patient has an intercept, and only the changes within patients
are compared. It is taken on ranks here
([`partial_spearman_within()`](https://bhagesh-h.github.io/cyRAVEN/reference/partial_spearman_within.md),
[`rank_f_within()`](https://bhagesh-h.github.io/cyRAVEN/reference/rank_f_within.md)),
as every other test of this file is. With two levels it is the
correlation with the 0/1 variable; with more, the rank F test of the
variable after the patients.

## Usage

``` r
clin_within_patient(y, x, pat, min_df = 3L)
```

## Arguments

- y:

  per-sample quantity.

- x:

  clinical variable: numeric, or a factor.

- pat:

  patient of each sample.

- min_df:

  fewest residual degrees of freedom. Default 3.

## Value

list(estimate, p.value, ci, effect, signed), or NULL where there is too
little variation within patients to test. `ci` is Fisher's interval for
a partial correlation, NA for more than two levels.

## Details

The visits of a patient used to be tested as independent samples. With
no true association, and patients who differ in both measurements, 14%
of p-values were below 0.05 for 12 patients with 3 visits and 27% for 8
with 6. With the patient held fixed 4-6% are, from 4 patients with 2
visits up, for normal and for skewed values. At 2 residual degrees of
freedom (3 patients with 2 visits) it was 10%, so fewer than 3 are not
tested.
