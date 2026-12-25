# cyRAVEN: Per-Sample Gating and Donor-Level Statistics for Flow and Mass Cytometry

Automated gating of flow, spectral and mass cytometry data (FCS files).
Gates are set in each sample from its own marker distributions, and
their uncertainty is carried over to the population frequencies.
Populations are defined in a 'YAML' file. Frequencies and marker
expression are compared between groups with one value per sample,
following Weber and others (2019)
[doi:10.1038/s42003-019-0415-5](https://doi.org/10.1038/s42003-019-0415-5)
. Also provides 'UMAP' embedding, clustering, batch correction, and
quality control of staining, acquisition, compensation and unmixing.

## Overview

[`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)
analyses a folder of FCS files or a `flowSet` in the stages below and
returns the population table as a `SummarizedExperiment`. Each stage can
also be called on its own:

1.  **Read**:
    [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md)
    resolves `$PnN`/`$PnS` to marker symbols, one channel per detector,
    linearises log-amplified channels, removes margin events, and
    applies the spillover matrix when the file carries one.

2.  **Transform**:
    [`derive_cofactor_pooled()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_cofactor_pooled.md)
    derives the arcsinh cofactor from the scatter-gated single cells,
    per panel or per marker.

3.  **Gate**:
    [`apply_gate_hierarchy()`](https://bhagesh-h.github.io/cyRAVEN/reference/apply_gate_hierarchy.md)
    derives scatter, singlet, viability and CD45 gates per sample;
    [`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md)
    places each marker threshold in the gap between negative and
    positive cells of that sample.

4.  **Score**:
    [`score_populations()`](https://bhagesh-h.github.io/cyRAVEN/reference/score_populations.md)
    counts the populations defined in the config (see "Config" in
    [`vignette("options", package = "cyRAVEN")`](https://bhagesh-h.github.io/cyRAVEN/articles/options.md)).

5.  **Embed**:
    [`run_umap()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_umap.md)
    builds one shared embedding per marker panel from a size-balanced
    subsample.

6.  **Test**:
    [`stats_group_comparison()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_group_comparison.md)
    for abundance,
    [`stats_marker_state()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_marker_state.md)
    for marker state, both on per-sample values.

7.  **Diagnose**:
    [`batch_mixing_report()`](https://bhagesh-h.github.io/cyRAVEN/reference/batch_mixing_report.md),
    [`stats_threshold_drift()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_threshold_drift.md),
    [`stats_confounding()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_confounding.md)
    and
    [`cluster_gate_agreement()`](https://bhagesh-h.github.io/cyRAVEN/reference/cluster_gate_agreement.md).

8.  **Explain**:
    [`explain_cluster()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_cluster.md)
    takes a cluster that matches no defined population and finds gates
    on pairs of markers that select its cells. It does not change the
    scored populations.

9.  **Report**: figures and CSVs, plus
    [`write_run_manifest()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_run_manifest.md).

`system.file("scripts", "cyraven.R", package = "cyRAVEN")` runs the same
function from the command line.

## Statistics

Tests use one value per sample. Cells of one sample are not independent
observations, so results computed on pooled cells have no p-value and
are labelled descriptive. See "Statistics" in
[`vignette("advanced", package = "cyRAVEN")`](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.md).

## Options

- `cyRAVEN.verbose`:

  one of `"none"`, `"inform"` (default) or `"debug"`; controls progress
  messaging. All messaging goes through
  [`message()`](https://rdrr.io/r/base/message.html), so
  [`suppressMessages()`](https://rdrr.io/r/base/message.html) also
  works.

- `cyRAVEN.max_raster_px`:

  hard ceiling on any figure's pixel dimension (default 30000), below
  the graphics device limit.

## See also

Useful links:

- <https://bhagesh-h.github.io/cyRAVEN/>

- <https://github.com/bhagesh-h/cyRAVEN>

- Report bugs at <https://github.com/bhagesh-h/cyRAVEN/issues>

## Author

**Maintainer**: Bhagesh Hunakunti <bhunakun@uni-bonn.de>
([ORCID](https://orcid.org/0000-0002-5957-8005)) \[copyright holder\]

Authors:

- Bhagesh Hunakunti <bhunakun@uni-bonn.de>
  ([ORCID](https://orcid.org/0000-0002-5957-8005)) \[copyright holder\]
