# Is this clinical variable a property of the patient or of the sample?

A cohort sampled at several timepoints has two kinds of clinical
variables:

## Usage

``` r
clin_variable_unit(v, patient_of = NULL)
```

## Arguments

- v:

  named vector sample_id -\> value for one clinical variable.

- patient_of:

  named vector sample_id -\> patient, or NULL.

## Value

`"patient"` or `"sample"`.

## Details

- Constant within a patient, such as age, sex or 28-day survival. The
  question is whether patients differ, so the samples of a patient are
  reduced to one value before testing. Treating them as independent
  would be pseudoreplication: six patients with three samples each would
  count as 18.

- Varying within a patient, such as a severity score recorded at each
  visit. The question is whether the population changes with the score
  in the same patient, so every sample is used and the patient is held
  fixed; see
  [`clin_within_patient()`](https://bhagesh-h.github.io/cyRAVEN/reference/clin_within_patient.md).

Without a patient column every sample counts as its own subject.
