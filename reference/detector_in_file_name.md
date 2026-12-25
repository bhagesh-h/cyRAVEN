# The control's detector as its file name states it

Names arrive in flowCore's
[`make.names()`](https://rdrr.io/r/base/make.names.html) form
(`PE.Cy7.A`, `X..RB613...A`), so the brackets and the X are dropped and
a name is matched as its runs of letters and digits with any separator
or none between them: `PE.Cy7.A` is found in `PE-Cy7 ctrl.fcs`,
`APC.Fire810.A` in `CD38 APC-Fire 810 (Cells).fcs` (OMIP-069, where
`APC` alone had matched). FACSDiva writes a "/" of a detector name as
`,2f,` in the file name. The longest name found wins.

## Usage

``` r
detector_in_file_name(file, det)
```

## Arguments

- file:

  file name.

- det:

  detector names of the file.

## Value

index into `det`, or NA when the file name holds none of them.
