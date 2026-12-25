# Read the unified sample sheet

One row per acquired file. Splits into the three structures the pipeline
consumes, applying the same coercions as the separate loaders so that a
study analysed either way produces the same numbers.

## Usage

``` r
read_samplesheet(
  path,
  fcs_files,
  column_map = default_column_map(),
  value_map = default_value_map(),
  reference_date = Sys.Date(),
  count_unit = "cells/uL"
)
```

## Arguments

- path:

  Path to the sheet (CSV or TSV; delimiter and encoding detected).

- fcs_files:

  The fcs files being analysed, for the coverage check.

- column_map:

  The column map. Default
  [`default_column_map()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_column_map.md).

- value_map:

  The value map. Default
  [`default_value_map()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_value_map.md).

- reference_date:

  The reference date. Default
  [`Sys.Date()`](https://rdrr.io/r/base/Sys.time.html).

- count_unit:

  "cells/uL" or "cells/mL"; the latter is divided by 1000.

## Value

list(smap, patients, counts, study_columns)

## Examples

``` r
set.seed(1)
paths <- simulate_cohort(tempfile("cohort"), n_donors = 4, n_cells = 500)
s <- read_samplesheet(
    paths$samples,
    list.files(paths$fcs, full.names = TRUE)
)
#> [12:21:36]   sample sheet: 4 row(s), 8 column(s) (,-separated, UTF-8)
#> [12:21:36]   4 patient rows; non-empty values per column:
#> [12:21:36]     patient_id            4/4 (100%)
#> [12:21:36]     sex                   4/4 (100%)
#> [12:21:36]     age_years             4/4 (100%)
#> [12:21:36]     cohort                4/4 (100%)
#> [12:21:36]   4 subject(s) with 3 attribute(s): sex, age_years, cohort
#> [12:21:36]   study variable(s) available to --group-column / --batch-column: day
s$smap
#>      file sample_id patient_id is_control  day
#> 1 S01.fcs       S01        D01      FALSE day1
#> 2 S02.fcs       S02        D02      FALSE day1
#> 3 S03.fcs       S03        D03      FALSE day2
#> 4 S04.fcs       S04        D04      FALSE day2
s$patients
#>   patient_id    sex age_years  cohort
#> 1        D01 female        44 control
#> 2        D02   male        52 patient
#> 3        D03   male        42 control
#> 4        D04 female        64 patient
```
