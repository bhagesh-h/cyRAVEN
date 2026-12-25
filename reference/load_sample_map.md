# Read and validate the sample map

Schema (see README): file, well, sample_id, patient_id, timepoint,
is_control, panel, fmo_for, control_group. Only `file` is required.

## Usage

``` r
load_sample_map(path, fcs_files)
```

## Arguments

- path:

  File path.

- fcs_files:

  The fcs files.

## Value

the sample map as a data.frame, one row per file, with lower-case column
names, `file` without its folder and, when present, `is_control` as a
logical.

## Details

`fmo_for` names the markers a file is the fluorescence-minus-one control
for, comma separated; `control_group` confines a control to the samples
sharing its value. Both are optional and inert when absent. See
[`parse_fmo_map()`](https://bhagesh-h.github.io/cyRAVEN/reference/parse_fmo_map.md).
A supplied map that does not cover every input file is a FATAL error:
guessing well-\>patient assignment from plate order would silently
mislabel patients.

## Examples

``` r
set.seed(1)
paths <- simulate_cohort(tempfile("cohort"), n_donors = 4, n_cells = 500)
smap <- load_sample_map(
    paths$samples,
    list.files(paths$fcs, full.names = TRUE)
)
head(smap)
#>      file sample_id patient_id is_control  cohort  day age_years    sex
#> 1 S01.fcs       S01        D01      FALSE control day1        44 female
#> 2 S02.fcs       S02        D02      FALSE patient day1        52   male
#> 3 S03.fcs       S03        D03      FALSE control day2        42   male
#> 4 S04.fcs       S04        D04      FALSE patient day2        64 female
```
