# Write the annotated config template

Copies the commented example configuration, which declares populations,
functional marker blocks and ratios, to `path` so it can be edited.

## Usage

``` r
write_config_template(path)
```

## Arguments

- path:

  file to write; an existing file is not overwritten.

## Value

invisibly, `path`.

## Examples

``` r
file <- tempfile(fileext = ".yaml")
write_config_template(file)
#> wrote the config template to /tmp/RtmpBfYHbu/file1b1d5525b772.yaml
#> edit the populations: section, then run with --check
head(readLines(file), 10)
#>  [1] "# ============================================================================="
#>  [2] "# cyRAVEN analysis configuration"                                               
#>  [3] "# ============================================================================="
#>  [4] "#"                                                                              
#>  [5] "# A run is described by two files:"                                             
#>  [6] "#"                                                                              
#>  [7] "#   samples.csv    one row per FCS file: sample, patient, group, batch and any" 
#>  [8] "#                  measured counts. See inst/examples/samples_template.csv."    
#>  [9] "#   analysis.yaml  this file: the populations and the settings for all samples."
#> [10] "#"                                                                              
```
