# Staining QC verdict per file

A file that is unstained, or whose staining failed, has almost no CD45+
events. It is flagged and left out of the embedding, and it is still
reported.

## Usage

``` r
staining_verdict(
  gate,
  declared_control = NA,
  min_cd45_pct = 5,
  force_include = FALSE,
  min_live_pct = NA_real_
)
```

## Arguments

- gate:

  The gate.

- declared_control:

  The declared control. Default `NA`.

- min_cd45_pct:

  The min cd45 pct. Default `5`.

- force_include:

  when TRUE (–include-qc-failed), a DECLARED sample (not a control) that
  would otherwise fail is included anyway, using whatever threshold was
  already computed. It is still excluded when the sample map itself says
  this is a control tube, that case is an unstained reference, and
  embedding it puts a cloud of background-only events in the shared
  space regardless of this flag. Only meant for the "too few samples to
  afford losing any" situation; the verdict text still records the
  forcing so it stays auditable in staining_qc.csv.

- min_live_pct:

  the assay's minimum live share of single cells, in percent, or NA
  (default) to report the share without judging it. A sample below it
  fails QC: "in case of low viability ... samples should be excluded
  from analysis" (den Braanker et al. 2021), which leaves the minimum to
  the assay. Judged only where a viability gate was applied.

## Value

list(..., qc_status, is_control, is_reference):

- `qc_status`: `"pass"`, `"control"` (an unstained reference tube) or
  `"failed"` (a biological sample whose staining or CD45 gate did not
  work). Controls and failed samples are both excluded.

- `is_control`: TRUE only for a control tube. Use `!include` for
  exclusion, which covers failed samples too.

- `is_reference`: the tube can also serve as the unstained reference for
  the thresholds of markers with one mode. Only a sample declared as a
  control qualifies, because the distributions of a failed sample are no
  negative reference. Where the sheet declares no controls
  (`declared = NA`), a control may be inferred.

## Examples

``` r
set.seed(1)
x <- example_cohort()
staining_verdict(x$gates$S01, declared_control = FALSE)
#> $pct_cd45_of_live
#> [1] 94.7619
#> 
#> $verdict
#> [1] "stained sample - included"
#> 
#> $qc_status
#> [1] "pass"
#> 
#> $include
#> [1] TRUE
#> 
#> $is_control
#> [1] FALSE
#> 
#> $is_reference
#> [1] FALSE
#> 
#> $pct_live_of_singlets
#> [1] 92.4601
#> 
#> $pct_live_if_dominant_dead
#> [1] NA
#> 
```
