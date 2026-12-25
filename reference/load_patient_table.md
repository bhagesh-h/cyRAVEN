# Read, filter, rename and translate the patient table

Detects the delimiter and the encoding (German exports are often
latin1), trims spaces, accepts variants of umlauts and converts decimal
commas. A value that is not in the dictionary is kept as it is and
reported.

## Usage

``` r
load_patient_table(
  path,
  column_map = default_column_map(),
  value_map = default_value_map(),
  reference_date = Sys.Date()
)
```

## Arguments

- path:

  File path.

- column_map:

  The column map. Default
  [`default_column_map()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_column_map.md).

- value_map:

  The value map. Default
  [`default_value_map()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_value_map.md).

- reference_date:

  The reference date. Default
  [`Sys.Date()`](https://rdrr.io/r/base/Sys.time.html).

## Value

a data.frame with one row per patient, with canonical column names and
translated values.

## Examples

``` r
# headers are renamed and German values translated
file <- tempfile(fileext = ".csv")
write.csv(
    data.frame(
        ID = c("D01", "D02"),
        Alter = c(54, 61),
        Geschlecht = c("w", "m")
    ),
    file,
    row.names = FALSE
)
load_patient_table(
    file,
    column_map = list(
        patient_id = "ID",
        age_years = "Alter",
        sex = "Geschlecht"
    )
)
#> [12:20:55]   patient table: 2 rows, 3 columns (,-separated, UTF-8)
#> [12:20:55]   2 patient rows; non-empty values per column:
#> [12:20:55]     patient_id            2/2 (100%)
#> [12:20:55]     age_years             2/2 (100%)
#> [12:20:55]     sex                   2/2 (100%)
#>   patient_id age_years    sex
#> 1        D01        54 female
#> 2        D02        61   male
```
