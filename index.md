# cyRAVEN

cyRAVEN is an R package for automated gating of flow, spectral and mass
cytometry data. It sets the gates of each sample from that sample’s
marker distributions, counts the cell populations defined in a config
file, and compares them between groups of samples. It writes tables,
figures and an HTML report.

## Installation

cyRAVEN needs R 4.1 or later. Install it from GitHub; its Bioconductor
and CRAN dependencies are installed with it:

`if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"BiocManager"``, quietly ``=`` ``TRUE``)``)`` `` `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"BiocManager"``)`` ``BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"remotes"``, ``"bhagesh-h/cyRAVEN"``)``)`

Once it is part of Bioconductor, `BiocManager::install("cyRAVEN")`
installs it.

On Linux the installation can stop with
`compilation failed for package 'cytolib'`. `cytolib`, which `flowCore`
needs, does not compile with version 1.93 of the package `BH`. Install
the version before it first:

[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"BH"``, repos ``=`` ``"https://p3m.dev/cran/2026-12-01"``)`` ``BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"remotes"``, ``"bhagesh-h/cyRAVEN"``)``, update ``=`` ``FALSE``)`

Some steps use further packages, for example clustering (`FlowSOM`) and
count models (`edgeR`). To install these too:

`BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"FlowSOM"``, ``"edgeR"``, ``"limma"``, ``"lme4"``, ``"PeacoQC"``,`` `` ``"SingleCellExperiment"``, ``"MASS"``, ``"hexbin"``, ``"readxl"``, ``"XML"``)``)`

A [container](#command-line-and-container) with everything installed is
available for computing clusters.

## Quick start

[`simulate_cohort()`](https://bhagesh-h.github.io/cyRAVEN/reference/simulate_cohort.md)
writes FCS files, a sample sheet and a config file of a small simulated
study with four controls and four patients.
[`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)
analyses them in about a minute.

[`library`](https://rdrr.io/r/base/library.html)`(`[`cyRAVEN`](https://bhagesh-h.github.io/cyRAVEN/)`)`` `` `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`` ``study`` ``<-`` `[`simulate_cohort`](https://bhagesh-h.github.io/cyRAVEN/reference/simulate_cohort.md)`(``"study"``)`` `` ``res`` ``<-`` `[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(``study``$``fcs``,`` `` samples ``=`` ``study``$``samples``,`` `` config ``=`` ``study``$``config``,`` `` group_column ``=`` ``"cohort"``,`` `` reference_group ``=`` ``"control"``,`` `` outdir ``=`` ``"results"``)`

The result is a `SummarizedExperiment` with one row per population and
one column per sample:

[`library`](https://rdrr.io/r/base/library.html)`(`[`SummarizedExperiment`](https://bioconductor.org/packages/SummarizedExperiment)`)`` `` ``res`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`assay`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``res``, ``"percent"``)``, ``1``)`` ``# percent of the CD45+ cells`` `[`colData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``res``)`` ``# sample sheet and staining quality`` ``metadata``(``res``)``$``group_tests`` ``# comparison of the groups`` `` `[`browseURL`](https://rdrr.io/r/utils/browseURL.html)`(``metadata``(``res``)``$``report``)`` ``# figures and tables`

All tables and figures are also written to `results/`.
`read_results("results")` reads the results of an earlier run.

For a real public data set, `write_demo_cohort("demo")` writes 35 small
FCS files from five patients.

## Your data

A run needs three inputs:

| Input | Option | Given as |
|----|----|----|
| FCS files | first argument | a folder, file names, or a `flowSet` |
| Sample sheet, one row per FCS file | `samples` | a CSV file or a data frame |
| Populations to count | `config` | a YAML file or a list |

**FCS files.** Export FCS 3.0 or 3.1 with uncompensated channel values.
The spillover matrix stays in the file (`$SPILLOVER`) and cyRAVEN
applies it. Spectral data: export the unmixed values. Mass cytometry:
use bead-normalised files and set `platform = "mass"` (see [Spectral and
mass cytometry](#spectral-and-mass-cytometry)). Name each marker in the
stain description (`$PnS`), for example `CD3`. Files whose path contains
`compensation`, `single stain` or `comp control` are skipped
(`exclude = ""` keeps them).

The examples below use this folder:

    data/
      fcs/            FCS files, subfolders allowed
      samples.csv     made in step 2
      analysis.yaml   made in step 3

### 1. List the marker names

These are the names the config must use.

[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(``"data/fcs"``, recursive ``=`` ``TRUE``, list_channels ``=`` ``TRUE``)`

### 2. Make the sample sheet

[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(``"data/fcs"``, recursive ``=`` ``TRUE``, write_samples ``=`` ``"data/samples.csv"``)`

Fill in `patient_id`, `cohort` and any other column you have. Set
`is_control` to `TRUE` for unstained and FMO tubes, and write the
markers an FMO tube lacks in `fmo_for` (for example `CD25`). Absolute
counts go into `count.<Population>` columns. Leave a column empty if you
don’t have it.

### 3. Make the config

[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(``write_template ``=`` ``"data/analysis.yaml"``)`

Replace the `populations:` section with your panel’s populations, using
the names from step 1:

``` yaml
populations:
  T cells:
    CD3: above
  CD4 T cells:
    CD3: above
    CD4: above
    CD8: below
  B cells:
    CD3: below
    CD19: above
```

Do not add `CD45: above`; every population is already counted inside the
CD45+ gate.

### 4. Check, then run

[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(``"data/fcs"``, recursive ``=`` ``TRUE``,`` `` samples ``=`` ``"data/samples.csv"``,`` `` config ``=`` ``"data/analysis.yaml"``,`` `` check ``=`` ``TRUE``)`

Fix what it reports until it ends with `no problems found`. Then run it
with your groups:

`res`` ``<-`` `[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(``"data/fcs"``, recursive ``=`` ``TRUE``,`` `` samples ``=`` ``"data/samples.csv"``,`` `` config ``=`` ``"data/analysis.yaml"``,`` `` group_column ``=`` ``"cohort"``,`` `` reference_group ``=`` ``"Healthy controls"``,`` `` outdir ``=`` ``"results"``)`

It uses two threads; `threads = 8` uses eight. Without `outdir` the
results go to a temporary folder, which R deletes when it closes.

### Compensation

Skip this if the files carry their own `$SPILLOVER` matrix; the log says
`applying file $SPILLOVER`. Otherwise there are two ways:

- `spillover = "data/spillover.csv"` applies one matrix to every file.
  The CSV has one column per detector and ones on the diagonal (the
  layout FlowJo and AutoSpill export).
- `single_stains = "data/single_stains", compute_spillover = TRUE`
  computes the matrix from single-stain controls of conventional data.
  The run stops if a control cannot be trusted.

## Use with other Bioconductor packages

A `flowSet` can be the input. Read it without a transformation, because
cyRAVEN compensates and transforms the values itself. Its `pData` is
used as the sample sheet:

`fs`` ``<-`` ``flowCore``::`[`read.flowSet`](https://rdrr.io/pkg/flowCore/man/read.flowSet.html)`(``path ``=`` ``"data/fcs"``, transformation ``=`` ``FALSE``,`` `` truncate_max_range ``=`` ``FALSE``)`` ``flowCore``::``pData``(``fs``)``$``cohort`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"control"``, ``"control"``, ``"patient"``, ``"patient"``)`` `` ``res`` ``<-`` `[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(``fs``, group_column ``=`` ``"cohort"``, reference_group ``=`` ``"control"``,`` `` config ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``populations ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`` `` ``"CD4 T cells"`` ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``CD3 ``=`` ``"above"``, CD4 ``=`` ``"above"``)``,`` `` ``"CD8 T cells"`` ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``CD3 ``=`` ``"above"``, CD8 ``=`` ``"above"``)``)``)``)`

`assay(res, "counts")` can be passed to packages that test counts, such
as `edgeR`. For the single cells, `export_catalyst = TRUE` writes a
`SingleCellExperiment` for `CATALYST`, and
[`as_sce()`](https://bhagesh-h.github.io/cyRAVEN/reference/as_sce.md)
makes one from a matrix of gated cells.

## Spectral and mass cytometry

| Data | Add to the call | Then read |
|----|----|----|
| Spectral, unmixed files | nothing; with `reference_spectra = "folder"`, the panel is also compared with AutoSpectral’s dye spectra | `unmixing_qc.csv`, `residual_spillover_pairs.csv` |
| Spectral, with the raw files | `raw_files = "data/raw"` | `unmixing_residual.png`: what the unmixing left unexplained |
| Mass cytometry, bead-normalised | `platform = "mass"` | `mass_events.csv`, `mass_spillover_positive.csv` |
| Mass cytometry, spillover measured on beads | `platform = "mass", spillover = "data/spill.csv"` | `mass_spillover_positive.csv` |

## Options for common tasks

| Task | Add to the call |
|----|----|
| Repeat visits of one patient | `paired_column = "patient_id", condition_column = "timepoint", mixed_model = TRUE` |
| Correct batches with one donor measured in each | `anchor` column in the sample sheet, then `batch_column = "batch", correct_batch = TRUE, batch_method = "anchor"` |
| Cytokine staining with an unstimulated well per donor | `background_sample` column in the sample sheet: each stimulated well’s row names its unstimulated well |
| Cluster without a population list, beside the gates | `cluster = TRUE, explore = TRUE` |
| Compare with your FlowJo gates, cell by cell | `manual_membership = "data/manual", manual_map = "data/map.csv"` ([how](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.html#comparing-with-a-flowjo-workspace-cell-by-cell)) |
| Use the gated cells elsewhere | `export_catalyst`, `export_spectre`, `export_cycondor`, `flowjo_export`, `export_gates` (each `= TRUE`) |
| Write the events left after every step as FCS files, not only the final cells | `export_filtered_fcs = "all"` |

[Inputs and
options](https://bhagesh-h.github.io/cyRAVEN/articles/options.md) lists
all options. On the command line the same options are written with
dashes: `group_column` is `--group-column`.

## Adjust the gating

Open `results/02_gating/png/gating_qc.png`. It draws every cut on its
sample’s data. Then change the config or the call and run again.

| What you see | Change |
|----|----|
| One sample’s cut is wrong | `sample_overrides:` in the config, below |
| A marker is cut wrongly in every sample | `thresholds:` in the config, below |
| A subset needs its cut inside its parent (Tregs in CD4 T cells) | `parent:` in the population, below |
| Many cuts are `tailgate` or `quantile_fallback` in `thresholds_used.csv` | `adaptive_gates = TRUE`; or `transform = "logicle"`; or an FMO tube |
| Some samples cannot place a cut the others can | `peer_cuts = TRUE` |
| Several tissues in one run | a `tissue` column in the sample sheet: peer cuts and the live-share check then compare samples of the same tissue (peer cuts use the whole panel where a tissue has too few samples) |
| A live or CD45 gate found no density minimum, so it keeps a fixed share | `auto_fix_gates = TRUE`: skips that gate (also turns on `peer_cuts`) |
| Singlet gate too tight or too loose | `singlet_mad_k = 4` (default 3) |
| Wrong viability channel | `viability_marker = "Zombie NIR"` |
| Live-cell dye (calcein), bright on living cells | `viability_dead_side = "lower"` |
| Few CD45+ cells by design, so samples fail staining QC | `min_cd45_pct = 2` (default 5) |
| Extra channels split one cohort into panels | `ignore_channels = "Dump*"` (autofluorescence channels are set aside without it) |
| A marker stained in only some files | `panel_optional_markers = "CD16"` |

``` yaml
# one sample, one marker
sample_overrides:
  PT-01_v1:
    CD14:
      threshold: 2.4
      set_by: "your initials"
      reason: "valley in the shoulder, see gating_qc.png"

# one marker, every sample
thresholds:
  CD38:
    threshold: 2.1    # fixed cut
  CD127:
    tail: lower       # the main peak is the positive cells

# a cut inside a parent population
populations:
  Tregs:
    parent: CD4 T cells
    CD25: above
    CD127: below
```

Cut values are on the scale of `gating_qc.png` and
`thresholds_used.csv`, where these cuts are marked `manual` and
`config`. Overrides are also listed in `run_manifest.txt`; changes by
`auto_fix_gates` and `peer_cuts` in `gate_adjustments.csv`.

## Read the results

Files are in `results/<step>/<format>/`, for example
`02_gating/csv/thresholds_used.csv`. The report and the `.rds`, `.gz`
and `.uwot` files are at the top.

| Open | For |
|----|----|
| `report.html` | all figures and tables |
| `02_gating/png/gating_qc.png` | every cut in every sample; check this first |
| `02_gating/csv/thresholds_used.csv` | each cut and how it was placed (`source`) |
| `03_qc/csv/staining_qc.csv` | samples that failed QC, and why |
| `04_populations/csv/population_frequencies.csv` | percent of CD45+ cells, with uncertainty |
| `08_statistics/csv/group_comparison_stats.csv` | group tests, one value per sample, or per donor for repeated samples |
| `10_filtered_fcs/fcs/06_cd45/` | the cells every result is based on, one FCS file per sample |

A `tailgate` or `quantile_fallback` cut found no gap between negative
and positive cells. Check that population before you report it.
`population_frequencies.csv` names such cuts beside each value
(`cuts_without_minimum`), and also cuts the resampling barely found
(`cut_unstable`) and other lineages’ definitions that match the same
cells (`overlaps_with`).

## Command line and container

The container holds R, cyRAVEN and all optional packages in fixed
versions. It is for computing clusters, scripts, and results that must
be reproduced exactly; other package versions can move gates and UMAP
coordinates slightly.

With [Docker](https://docs.docker.com/get-docker/):

``` bash
docker pull bhagesh/cyraven:0.99.0
docker run --rm \
  -v "$PWD/data:/data:ro" -v "$PWD/results:/results" \
  bhagesh/cyraven:0.99.0 \
  --dir /data/fcs --recursive \
  --samples /data/samples.csv \
  --config /data/analysis.yaml \
  --group-column cohort \
  --reference-group "Healthy controls" \
  --outdir /results
```

With
[Apptainer](https://apptainer.org/docs/admin/main/installation.html) or
Singularity:

``` bash
apptainer pull cyraven.sif docker://bhagesh/cyraven:0.99.0
mkdir -p results
apptainer run --bind "$PWD/data:/data:ro,$PWD/results:/results" cyraven.sif \
  --dir /data/fcs --recursive \
  --samples /data/samples.csv \
  --config /data/analysis.yaml \
  --group-column cohort \
  --reference-group "Healthy controls" \
  --outdir /results
```

[Inputs and
options](https://bhagesh-h.github.io/cyRAVEN/articles/options.html#command-line-and-container)
has the details, and the steps to build the container yourself.

## Documentation

| Page | Contents |
|----|----|
| [Worked example](https://bhagesh-h.github.io/cyRAVEN/articles/cyRAVEN.md) | a complete analysis in R, and its main steps one at a time |
| [Inputs and options](https://bhagesh-h.github.io/cyRAVEN/articles/options.md) | every input column, config section and option |
| [About](https://bhagesh-h.github.io/cyRAVEN/articles/about.md) | how each step works and the reasons for the methods |
| [Pipeline diagram](https://github.com/bhagesh-h/cyRAVEN/blob/source/PIPELINE.md) | the steps, the tools each uses, their inputs and the results folders |
| [Advanced](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.md) | explore mode, diagnostics, every output file, statistics |
| [Gallery](https://bhagesh-h.github.io/cyRAVEN/articles/gallery.md) | every figure, and what to check in it |
| [Limitations](https://bhagesh-h.github.io/cyRAVEN/articles/limitations.md) | known limitations and how to handle them |
| [Reference](https://bhagesh-h.github.io/cyRAVEN/reference/index.md) | every exported R function |

## Citation

[`citation`](https://rdrr.io/r/utils/citation.html)`(``"cyRAVEN"``)`

The DOI
[10.5281/zenodo.25611718](https://doi.org/10.5281/zenodo.25611718)
stands for all versions and leads to the newest one. Each release also
has its own DOI on Zenodo.

Also cite FlowSOM (Van Gassen et al., 2015, *Cytometry A* 87:636) if you
use the clustering, and diffcyt (Weber et al., 2019, *Commun Biol*
2:183) for the differential state tests. With `edger = TRUE`, also cite
edgeR (Robinson et al., 2010, *Bioinformatics* 26:139); with
`peacoqc = TRUE`, PeacoQC (Emmaneel et al., 2022, *Cytometry A*
101:325).

## Questions and errors

If the documentation and the package disagree, or a run fails, please
[open an issue](https://github.com/bhagesh-h/cyRAVEN/issues).

## Licence

GPL-3. See
[LICENSE](https://github.com/bhagesh-h/cyRAVEN/blob/main/LICENSE).
