# Derive a sample label from the FCS keywords or filename

Used when no sample sheet is supplied. Takes \$WELLID, then \$SMNO, then
the file name.

## Usage

``` r
derive_sample_id(fname, kw = NULL)
```

## Arguments

- fname:

  The fname.

- kw:

  The kw.

## Value

the sample label, one string.
