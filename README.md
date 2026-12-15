# cyRAVEN <img src="man/figures/logo.png" alt="cyRAVEN logo" width="140" align="right"/>

<!-- badges: start -->
[![R-CMD-check](https://github.com/bhagesh-h/cyRAVEN/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/bhagesh-h/cyRAVEN/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/bhagesh-h/cyRAVEN/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/bhagesh-h/cyRAVEN/actions/workflows/pkgdown.yaml)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

<div class="readme-only">

**Documentation: <https://bhagesh-h.github.io/cyRAVEN/>**

</div>

cyRAVEN gates every FCS file separately and writes population frequencies,
marker expression, a UMAP and group statistics into one `report.html`.

## Quick start

You need [Docker](https://docs.docker.com/get-docker/). On Windows, use Git
Bash or WSL and put `MSYS_NO_PATHCONV=1` in front of each command.

### 1. Get the image

```bash
docker pull bhagesh/cyraven:1.0.0
docker tag bhagesh/cyraven:1.0.0 cyraven:1.0.0
```

### 2. Run the demo

Writes 35 FCS files, a sample sheet and a config into `demo/`, then analyses
them.

```bash
docker run --rm -v "$PWD:/w" cyraven:1.0.0 --demo /w/demo
```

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

Open `results/report.html`.

## Your data

### Input files

```
data/
  fcs/            FCS files, subfolders allowed
  samples.csv     one row per FCS file
  analysis.yaml   the populations to score
  spillover.csv   only if the files carry no usable spillover matrix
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
files and add `--platform mass`. Name each marker in the stain
description (`$PnS`), for example `CD3`. Files whose path contains
`compensation`, `single stain` or `comp control` are skipped
(`--exclude ''` keeps them).

### 1. List the marker names

These are the names `analysis.yaml` must use.

```bash
docker run --rm -v "$PWD/data:/data:ro" \
  cyraven:1.0.0 --dir /data/fcs --recursive --list-channels
```

### 2. Make the sample sheet

```bash
docker run --rm -v "$PWD/data:/data" \
  cyraven:1.0.0 --dir /data/fcs --recursive \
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
| `report.html` | everything, numbered and searchable |
| `gating_qc.png` | every cut, per sample; read it first |
| `thresholds_used.csv` | each cut and how it was placed (`source`) |
| `staining_qc.csv` | samples that failed QC, and why |
| `population_frequencies.csv` | percent of CD45+ cells, with uncertainty |
| `group_comparison_stats.csv` | group tests, one value per sample |

A `tailgate` or `quantile_fallback` cut found no gap between negative and
positive cells. Check that population before you report it.

## Documentation

| Page | Contents |
|---|---|
| [Inputs and options](https://bhagesh-h.github.io/cyRAVEN/articles/cyRAVEN.html) | every input column, config section and option |
| [About](https://bhagesh-h.github.io/cyRAVEN/articles/about.html) | how each step works, and why |
| [Terms](https://bhagesh-h.github.io/cyRAVEN/articles/flow-cytometry.html) | flow cytometry terms used here |
| [Advanced](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.html) | explore mode, diagnostics, every output file, statistics |
| [Gallery](https://bhagesh-h.github.io/cyRAVEN/articles/gallery.html) | every figure, and what to check in it |
| [Limitations](https://bhagesh-h.github.io/cyRAVEN/articles/limitations.html) | what a result can and cannot support |
| [Reference](https://bhagesh-h.github.io/cyRAVEN/reference/index.html) | every exported R function |

All of it as one PDF:
[cyRAVEN-manual.pdf](https://bhagesh-h.github.io/cyRAVEN/cyRAVEN-manual.pdf).

## Singularity or Apptainer

```bash
apptainer build cyraven.sif inst/scripts/cyraven.def
apptainer run cyraven.sif --demo "$PWD/demo"
```

See [Inputs and options](https://bhagesh-h.github.io/cyRAVEN/articles/cyRAVEN.html#singularity-or-apptainer).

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

## How parts of this were written

Commit messages and parts of the documentation were drafted with Anthropic's
Claude through [Claude Code](https://claude.com/claude-code). The code and
its results are the author's, and every number in the documentation comes
from a run. If the documentation and the package disagree, please
[open an issue](https://github.com/bhagesh-h/cyRAVEN/issues).

## Licence

GPL-3. See [LICENSE](https://github.com/bhagesh-h/cyRAVEN/blob/main/LICENSE).
