# Coerce, derive and translate the subject columns of a metadata table

Converts numbers, removes placeholders, derives the age from the date of
birth and translates free text with the dictionary.

## Usage

``` r
normalise_patient_columns(
  out,
  value_map = default_value_map(),
  reference_date = Sys.Date()
)
```

## Arguments

- out:

  data.frame whose columns already carry canonical English names.

- value_map:

  The value map. Default
  [`default_value_map()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_value_map.md).

- reference_date:

  The reference date. Default
  [`Sys.Date()`](https://rdrr.io/r/base/Sys.time.html).

## Value

`out` with the same columns, coerced and translated, carrying an
`untranslated` attribute.

## Details

Subject columns come from a patient table
([`load_patient_table()`](https://bhagesh-h.github.io/cyRAVEN/reference/load_patient_table.md))
or from the sample sheet
([`read_samplesheet()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_samplesheet.md)).
Both use this function, so both give the same values.
