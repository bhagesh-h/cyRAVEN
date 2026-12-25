# The text logo shown above the command-line help

The crow and the name are read from `inst/banner.txt`, a character
rendering of `man/figures/logo.png`. The last line, the version, is
added here from the installed package, so it follows `Version:` in
DESCRIPTION without editing the file. It is centred under the name,
which is the last six lines of the file.

## Usage

``` r
cyraven_banner(version = as.character(utils::packageVersion("cyRAVEN")))
```

## Arguments

- version:

  the version to show; by default that of the installed package.

## Value

character vector, one element per line; empty if the file is missing.
