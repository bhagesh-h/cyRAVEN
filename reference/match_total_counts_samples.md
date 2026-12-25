# Match parsed total counts to this run's sample_id, on patient and timepoint

A yield belongs to one draw, so the same patient at d0 and d7 has two
measurements. If the sheet has no timepoint row, the patient alone is
used, and only where this is unambiguous: a patient with several
acquisitions and one yield without a timepoint is reported as unmatched.
A yield with a timepoint matches only an acquisition at that timepoint,
also when the run holds a single acquisition of the patient.

## Usage

``` r
match_total_counts_samples(tc, smap)
```

## Arguments

- tc:

  Parsed total counts.

- smap:

  Sample map joining sample_id to patient_id.

## Value

`tc` with its `sample_id` column filled in, without the rows that
matched no single acquisition.
