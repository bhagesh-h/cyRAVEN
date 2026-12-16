# cyRAVEN <img src="man/figures/logo.png" alt="cyRAVEN logo" width="140" align="right"/>

<!-- badges: start -->
[![R-CMD-check](https://github.com/bhagesh-h/cyRAVEN/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/bhagesh-h/cyRAVEN/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/bhagesh-h/cyRAVEN/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/bhagesh-h/cyRAVEN/actions/workflows/pkgdown.yaml)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

<div class="readme-only">

**Documentation: <https://bhagesh-h.github.io/cyRAVEN/>**

</div>

cyRAVEN is an R package for immunophenotyping with flow, spectral and mass
cytometry. It is made for studies with many samples, for example blood from
patients and healthy controls stained with the same antibody panel. It finds the
cell populations you define, such as CD4 T cells or classical monocytes, measures
their frequency and marker expression in every sample, and tests whether they
differ between groups.

Staining intensity varies between samples, for example with the antibody lot or
the day of measurement. A gate drawn on one sample can therefore be in the wrong
place in another. Adjusting gates by hand takes time, and the result depends on
the person who does it. cyRAVEN uses the same gating rules for all samples and
places each gate according to the marker distribution of the sample itself. It
also estimates how much each frequency depends on the exact position of the
gates, and marks the gates that you should check by eye.

An analysis has five steps:

1. **Preparation.** The spillover matrix stored in each file is applied, and the
   values are transformed for gating. Unmixed spectral files need no matrix.
2. **Cell selection.** Debris, doublets and dead cells are removed. If the panel
   contains CD45, only CD45+ cells are kept.
3. **Gating.** Every marker gets a threshold in every sample. Cells are then
   assigned to populations by your definitions, for example CD3+ CD4+ CD8- for
   CD4 T cells.
4. **UMAP and clustering.** A UMAP shows cells of all samples together. Optional
   clustering can find populations that your definitions do not cover.
5. **Group comparison.** Frequencies and marker expression are compared between
   groups with one value per sample, because cells from the same sample are not
   independent observations.

cyRAVEN also checks the staining, the stability of the measurement, the
compensation or unmixing, and differences between batches.

You provide the FCS files, a table that describes the samples and a text file
with the population definitions. Spectral files must be unmixed, and mass
cytometry files normalised, before the analysis. cyRAVEN runs on the command line
in a Docker or Singularity container, or from R. The results are tables, figures,
the selected cells of each sample as FCS files, and an HTML report. The
[Gallery](https://bhagesh-h.github.io/cyRAVEN/articles/gallery.html) shows example results from public
data.

## Quick start

You need [Docker](https://docs.docker.com/get-docker/), or Singularity or
[Apptainer](https://apptainer.org/docs/admin/main/installation.html), which many
computing clusters have. With Singularity write `singularity` for `apptainer`.
On Windows, use Docker from Git Bash or WSL and put `MSYS_NO_PATHCONV=1` in
front of each command.

### 1. Get the container

Docker:

```bash
docker pull bhagesh/cyraven:1.0.0
docker tag bhagesh/cyraven:1.0.0 cyraven:1.0.0
```

Singularity or Apptainer:

```bash
apptainer pull cyraven.sif docker://bhagesh/cyraven:1.0.0
```

The container holds everything except your files, and a run needs no network.

### 2. Run the demo

Write 35 small FCS files, a sample sheet and a config into `demo/`:

```bash
docker run --rm -v "$PWD:/w" cyraven:1.0.0 --demo /w/demo
```

```bash
apptainer run cyraven.sif --demo "$PWD/demo"
```

Analyse them. With Docker:

```bash
docker run --rm \
  -v "$PWD/demo:/data:ro" -v "$PWD/results:/results" \
  cyraven:1.0.0 \
  --dir /data/fcs \
  --samples /data/samples.csv \
  --config /data/panel.yaml \
  --group-column cohort \
  --reference-group "GvHD grade 1" \
  --outdir /results
```

With Singularity or Apptainer:

```bash
mkdir -p results
apptainer run --bind "$PWD/demo:/data:ro,$PWD/results:/results" cyraven.sif \
  --dir /data/fcs \
  --samples /data/samples.csv \
  --config /data/panel.yaml \
  --group-column cohort \
  --reference-group "GvHD grade 1" \
  --outdir /results
```

Open `results/report.html`.

### Docker and Singularity side by side

Only the start of a command differs. Everything after the container's name is
the same.

| | Docker | Singularity or Apptainer |
|---|---|---|
| Start | `docker run --rm` | `apptainer run` |
| Show a folder to the container | `-v "$PWD/data:/data"` | `--bind "$PWD/data:/data"` |
| Container | `cyraven:1.0.0` | `cyraven.sif` |
| Run R in it | `docker run --rm --entrypoint Rscript cyraven:1.0.0` | `apptainer exec cyraven.sif Rscript` |
| Results folder | made for you | make it first: `mkdir -p results` |

## Your data

### Input files

```
data/
  fcs/            FCS files, subfolders allowed
  samples.csv     one row per FCS file
  analysis.yaml   the populations to score
  spillover.csv   only if the files have no matrix
```

| File | Needed | Made by |
|---|---|---|
| FCS files | yes | the cytometer (see below) |
| `samples.csv` | yes | `--write-samples`, then you fill in the columns |
| `analysis.yaml` | yes | `--write-template`, then you edit `populations:` |
| `spillover.csv` | no | exported from one FCS file, or from your compensation software |
| Unstained or FMO tubes | no | rows in `samples.csv` (`is_control`, `fmo_for`) |
| Absolute counts | no | `count.<Population>` columns in `samples.csv` |

**FCS files.** Export FCS 3.0 or 3.1 with uncompensated channel values. The
spillover matrix stays in the file (`$SPILLOVER`) and cyRAVEN applies it.
Spectral data: export the unmixed values. Mass cytometry: use bead-normalised
files and add `--platform mass` (see [Spectral and mass cytometry](#spectral-and-mass-cytometry)). Name each marker in the stain
description (`$PnS`), for example `CD3`. Files whose path contains
`compensation`, `single stain` or `comp control` are skipped
(`--exclude ''` keeps them).

### 1. List the marker names

These are the names `analysis.yaml` must use.

```bash
docker run --rm -v "$PWD/data:/data:ro" \
  cyraven:1.0.0 --dir /data/fcs --recursive --list-channels
```

```bash
apptainer run --bind "$PWD/data:/data:ro" \
  cyraven.sif --dir /data/fcs --recursive --list-channels
```

### 2. Make the sample sheet

```bash
docker run --rm -v "$PWD/data:/data" \
  cyraven:1.0.0 --dir /data/fcs --recursive \
  --write-samples /data/samples.csv
```

```bash
apptainer run --bind "$PWD/data:/data" \
  cyraven.sif --dir /data/fcs --recursive \
  --write-samples /data/samples.csv
```

Fill in `patient_id`, `cohort` and any other column you have. Set
`is_control` to `TRUE` for unstained and FMO tubes, and write the markers an
FMO tube lacks in `fmo_for` (for example `CD25`). Leave a column empty if you
don't have it.

### 3. Make the config

```bash
docker run --rm -v "$PWD/data:/data" \
  cyraven:1.0.0 --write-template /data/analysis.yaml
```

```bash
apptainer run --bind "$PWD/data:/data" \
  cyraven.sif --write-template /data/analysis.yaml
```

Replace the `populations:` section with your panel's populations, using the
names from step 1:

```yaml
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

### 4. Compensation (only if needed)

Skip this if the files carry their own `$SPILLOVER` matrix; the log says
`applying file $SPILLOVER`. To check or edit a file's matrix, write it to a
CSV:

```bash
docker run --rm -v "$PWD/data:/data" --entrypoint Rscript cyraven:1.0.0 -e '
f  <- list.files("/data/fcs", "[.]fcs$", full.names = TRUE, recursive = TRUE)[1]
ff <- flowCore::read.FCS(f, transformation = FALSE)
sp <- Filter(Negate(is.null), flowCore::spillover(ff))[[1]]
write.csv(sp, "/data/spillover.csv", row.names = FALSE)'
```

With Singularity or Apptainer, replace the first line with
`apptainer exec --bind "$PWD/data:/data" cyraven.sif Rscript -e '`.

The CSV has one column per detector and ones on the diagonal (the layout
FlowJo and AutoSpill export). Add `--spillover /data/spillover.csv` to the run
to apply it to every file.

### 5. Check, then run

```bash
docker run --rm \
  -v "$PWD/data:/data:ro" -v "$PWD/results:/results" \
  cyraven:1.0.0 \
  --dir /data/fcs --recursive \
  --samples /data/samples.csv \
  --config /data/analysis.yaml \
  --outdir /results \
  --check
```

```bash
mkdir -p results
apptainer run --bind "$PWD/data:/data:ro,$PWD/results:/results" cyraven.sif \
  --dir /data/fcs --recursive \
  --samples /data/samples.csv \
  --config /data/analysis.yaml \
  --outdir /results \
  --check
```

Fix what it reports until it ends with `no problems found`. Then run the same
command without `--check`, with your groups:

```bash
docker run --rm \
  -v "$PWD/data:/data:ro" -v "$PWD/results:/results" \
  cyraven:1.0.0 \
  --dir /data/fcs --recursive \
  --samples /data/samples.csv \
  --config /data/analysis.yaml \
  --group-column cohort \
  --reference-group "Healthy controls" \
  --outdir /results
```

```bash
apptainer run --bind "$PWD/data:/data:ro,$PWD/results:/results" cyraven.sif \
  --dir /data/fcs --recursive \
  --samples /data/samples.csv \
  --config /data/analysis.yaml \
  --group-column cohort \
  --reference-group "Healthy controls" \
  --outdir /results
```

## Spectral and mass cytometry

Add these to the command above.

| Data | Add | Then read |
|---|---|---|
| Spectral, unmixed files | nothing; dye spectra are in the container | `unmixing_qc.csv`, `residual_spillover_pairs.csv` |
| Spectral, with the raw files | `--raw-files /data/raw` | `unmixing_residual.png`: what the unmixing left unexplained |
| Mass cytometry, bead-normalised | `--platform mass` | `mass_events.csv`, `mass_spillover_positive.csv` |
| Mass cytometry, spillover measured on beads | `--platform mass --spillover /data/spill.csv` | `mass_spillover_positive.csv` |

## Options for common tasks

| Task | Add |
|---|---|
| Correct batches with one donor measured in each | `anchor` column in `samples.csv`, then `--batch-column batch --correct-batch --batch-method anchor` |
| Compare with your FlowJo gates, cell by cell | `--manual-membership /data/manual --manual-map /data/map.csv` ([how](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.html#comparing-with-a-flowjo-workspace-cell-by-cell)) |
| Cluster without a population list, beside the gates | `--cluster --explore` |
| Use the gated cells elsewhere | `--export-catalyst`, `--export-spectre`, `--export-cycondor`, `--flowjo-export`, `--export-gates` |
| Write the events left after every step as FCS files, not only the final cells | `--export-filtered-fcs all` |
| Repeat visits of one patient | `--paired-column patient_id --condition-column timepoint --mixed-model` |

## Adjust the gating

Open `results/gating_qc.png`. It draws every cut on its sample's data. Then
change the config or the command and run again.

| What you see | Change |
|---|---|
| One sample's cut is wrong | `sample_overrides:` in the config, below |
| A marker is cut wrongly in every sample | `thresholds:` in the config, below |
| A subset needs its cut inside its parent (Tregs in CD4 T cells) | `parent:` in the population, below |
| Many cuts are `tailgate` or `quantile_fallback` in `thresholds_used.csv` | `--adaptive-gates`; or `--transform logicle`; or an FMO tube |
| Some samples cannot place a cut the others can | `--peer-cuts` |
| A live or CD45 gate found no density minimum, so it keeps a fixed share | `--auto-fix-gates`: skips that gate (also turns on `--peer-cuts`) |
| Singlet gate too tight or too loose | `--singlet-mad-k 4` (default 3) |
| Wrong viability channel | `--viability-marker "Zombie NIR"` |
| Live-cell dye (calcein), bright on living cells | `--viability-dead-side lower` |
| Few CD45+ cells by design, so samples fail staining QC | `--min-cd45-pct 2` (default 5) |
| Extra channels split one cohort into panels | `--ignore-channels 'Dump*'` (autofluorescence channels are set aside without it) |
| A marker stained in only some files | `--panel-optional-markers CD16` |

```yaml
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

Cut values are on the scale of `gating_qc.png` and `thresholds_used.csv`,
where these cuts are marked `manual` and `config`. Overrides are also listed in
`run_manifest.txt`; `--auto-fix-gates` and `--peer-cuts` changes in
`gate_adjustments.csv`.

## Read the results

| Open | For |
|---|---|
| `report.html` | all figures and tables |
| `gating_qc.png` | every cut in every sample; check this first |
| `thresholds_used.csv` | each cut and how it was placed (`source`) |
| `staining_qc.csv` | samples that failed QC, and why |
| `population_frequencies.csv` | percent of CD45+ cells, with uncertainty |
| `group_comparison_stats.csv` | group tests, one value per sample |
| `filtered_fcs/06_cd45/` | the cells every result is based on, one FCS file per sample |

A `tailgate` or `quantile_fallback` cut found no gap between negative and
positive cells. Check that population before you report it.

## Documentation

| Page | Contents |
|---|---|
| [Inputs and options](https://bhagesh-h.github.io/cyRAVEN/articles/cyRAVEN.html) | every input column, config section and option |
| [About](https://bhagesh-h.github.io/cyRAVEN/articles/about.html) | how each step works and the reasons for the methods |
| [Terms](https://bhagesh-h.github.io/cyRAVEN/articles/flow-cytometry.html) | flow cytometry terms used here |
| [Advanced](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.html) | explore mode, diagnostics, every output file, statistics |
| [Gallery](https://bhagesh-h.github.io/cyRAVEN/articles/gallery.html) | every figure, and what to check in it |
| [Limitations](https://bhagesh-h.github.io/cyRAVEN/articles/limitations.html) | known limitations and how to handle them |
| [Reference](https://bhagesh-h.github.io/cyRAVEN/reference/index.html) | every exported R function |

All of it as one PDF:
[cyRAVEN-manual.pdf](https://bhagesh-h.github.io/cyRAVEN/cyRAVEN-manual.pdf).

## Build the container yourself

From a copy of the source (`git clone https://github.com/bhagesh-h/cyRAVEN`),
in its top folder. Takes 15 to 30 minutes.

```bash
docker build -t cyraven:1.0.0 -f inst/scripts/Dockerfile .
```

```bash
apptainer build cyraven.sif inst/scripts/cyraven.def
```

## Without a container

Outside the image, other package versions can move gates and UMAP coordinates
slightly.

```r
install.packages("BiocManager")
BiocManager::install("flowCore")
remotes::install_github("bhagesh-h/cyRAVEN")
```

```r
library(cyRAVEN)
write_demo_cohort("demo")
run_cyraven(list(
  dir = "demo/fcs", outdir = "results",
  samples = "demo/samples.csv",
  config = "demo/panel.yaml",
  group_column = "cohort",
  reference_group = "GvHD grade 1"))
```

## Citation

```r
citation("cyRAVEN")
```

Also cite FlowSOM (Van Gassen et al., 2015, *Cytometry A* 87:636) if you use
the clustering, and diffcyt (Weber et al., 2019, *Commun Biol* 2:183) for the
differential state tests. With `--edger`, also cite edgeR (Robinson et al.,
2010, *Bioinformatics* 26:139); with `--peacoqc`, PeacoQC (Emmaneel et al.,
2022, *Cytometry A* 101:325).

## Questions and errors

If the documentation and the package disagree, or a run fails, please
[open an issue](https://github.com/bhagesh-h/cyRAVEN/issues).

## Licence

GPL-3. See [LICENSE](https://github.com/bhagesh-h/cyRAVEN/blob/main/LICENSE).
