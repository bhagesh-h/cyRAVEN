# Which step a file name belongs to

The first pattern that matches the file's base name decides. A name no
pattern matches stays at the top of the results folder, so a file from
an unknown source is moved nowhere.

## Usage

``` r
output_step_patterns()
```

## Value

data.frame of `pattern` (regex on the base name) and `step` (key in
[`output_steps()`](https://bhagesh-h.github.io/cyRAVEN/reference/output_steps.md)),
in order of precedence.
