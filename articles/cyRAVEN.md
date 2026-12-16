# Inputs and options

Input files, the config file and all command-line options. For a first
analysis, see the [Quick
start](https://bhagesh-h.github.io/cyRAVEN/index.html#quick-start).

Every command below assumes this layout and these two mounts:

    data/fcs/          FCS files
    data/samples.csv   sample sheet
    data/analysis.yaml config
    results/           output

``` bash
docker run --rm \
  -v "$PWD/data:/data:ro" -v "$PWD/results:/results" \
  cyraven:1.0.0 \
  --dir /data/fcs --recursive \
  --samples /data/samples.csv \
  --config /data/analysis.yaml \
  --outdir /results
```

The same with Singularity or Apptainer (write `singularity` for
`apptainer` if that is what your system has):

``` bash
mkdir -p results
apptainer run --bind "$PWD/data:/data:ro,$PWD/results:/results" cyraven.sif \
  --dir /data/fcs --recursive \
  --samples /data/samples.csv \
  --config /data/analysis.yaml \
  --outdir /results
```

Every other command on these pages is written for Docker. To run it with
Singularity, change only its start:

| Docker | Singularity or Apptainer |
|----|----|
| `docker run --rm` | `apptainer run` |
| `-v "$PWD/data:/data"`, once per folder | `--bind "$PWD/data:/data"`, more folders after a comma |
| `cyraven:1.0.0` | `cyraven.sif` |
| `docker run --rm --entrypoint Rscript ... cyraven:1.0.0 -e '...'` | `apptainer exec ... cyraven.sif Rscript -e '...'` |
| `-e NAME=value` | `--env NAME=value` |

Paths in flags are paths inside the container. `--outdir` must be inside
a mounted folder. In PowerShell write `${PWD}` and end continued lines
with a backtick.

## Setup

### Docker

``` bash
docker pull bhagesh/cyraven:1.0.0
docker tag bhagesh/cyraven:1.0.0 cyraven:1.0.0
```

To build the image from source (15 to 30 minutes):

``` bash
git clone https://github.com/bhagesh-h/cyRAVEN
cd cyRAVEN
docker build -t cyraven:1.0.0 -f inst/scripts/Dockerfile .
```

### Singularity or Apptainer

For clusters without Docker. Convert the Docker image:

``` bash
apptainer pull cyraven.sif docker://bhagesh/cyraven:1.0.0
```

Or build the container from its definition file, without the Docker
image (15 to 30 minutes, about 10 GB of temporary space):

``` bash
git clone https://github.com/bhagesh-h/cyRAVEN
cd cyRAVEN
apptainer build cyraven.sif inst/scripts/cyraven.def
```

- You run as yourself. Your home and the current folder are visible
  without `--bind`, so paths of your own system work too:
  `--dir "$PWD/data/fcs" --outdir "$PWD/results"`.
- The results folder has to exist before it can be bound.
- R packages, `.Rprofile` and `.Renviron` in your home are ignored.
- It uses 4 threads unless you set `OMP_NUM_THREADS` or `--threads`.
- In a batch job, ask for the memory the run needs: a run stopped for
  memory writes no report.

### What is in it

Both hold R 4.4.3, a dated CRAN snapshot, Bioconductor 3.20 and the
reference spectra for spectral panels. A run reads only the files you
give it and needs no network.

## FCS files

| Requirement | Detail |
|----|----|
| Format | FCS 3.0 or 3.1 |
| Values | Uncompensated, with the instrument’s `$SPILLOVER` matrix in the file. Spectral: the unmixed values |
| Marker names | In the stain description, `$PnS` (`CD3`, `HLA-DR`). `$PnN` is used where `$PnS` is empty |
| Scatter | FSC-A and SSC-A for the scatter gate; FSC-H for the singlet gate, which is skipped without it |
| Viability dye | Optional; detected by name, or named with `--viability-marker` |
| CD45 | Optional; without it every live cell is the parent and the log warns |
| Time | Optional; needed for the acquisition stability check |

List the names the config must use:

``` bash
docker run --rm -v "$PWD/data:/data:ro" \
  cyraven:1.0.0 --dir /data/fcs --recursive --list-channels
```

| Situation | Option |
|----|----|
| Files in subfolders | `--recursive` |
| Only some files | `--pattern 'd7.*[.]fcs$'` (regex on the file name), or `--files a.fcs,b.fcs` |
| Drop files | `--exclude 'unstained'`. The default drops paths containing `compensation`, `single stain` or `comp control`; `--exclude ''` keeps everything |
| Extra channels split one cohort into panels | `--ignore-channels 'Dump*,CD161'` (whole names, case-insensitive, `*` is a glob). Autofluorescence channels from unmixing (`AF color 1`, `AF`) are set aside without it and used for quality control |
| A marker stained in only some files | `--panel-optional-markers CD16,LAG-3`: one panel; populations needing it are UNAVAILABLE where it is absent |
| Large files | `--max-events-per-file 300000`: events sampled evenly through the acquisition |

Files with different marker sets form separate panels, each with its own
cofactor, thresholds and UMAP.

## Sample sheet

``` bash
docker run --rm -v "$PWD/data:/data" \
  cyraven:1.0.0 --dir /data/fcs --recursive \
  --write-samples /data/samples.csv
```

One row per FCS file. Only `file` is required; an absent column turns
off what needs it.

    file,sample_id,patient_id,is_control,fmo_for,timepoint,batch,cohort,sex,age_years,count.Monocytes
    HC-01.fcs,HC-01,HC-01,FALSE,,baseline,2025-03-04,Healthy controls,female,34,420
    PT-01_v1.fcs,PT-01_v1,PT-01,FALSE,,baseline,2025-03-11,Patients,male,41,610
    PT-01_v2.fcs,PT-01_v2,PT-01,FALSE,,week12,2025-06-02,Patients,male,41,540
    unstained.fcs,unstained,,TRUE,,,2025-03-04,,,,
    fmo_CD25.fcs,fmo_CD25,,TRUE,CD25,,2025-03-04,,,,

| Column | Meaning |
|----|----|
| `file` | FCS file name, matched on the base name. Required |
| `sample_id` | Name used in every output. Default: from the file name |
| `well` | Used as the name when `sample_id` is empty |
| `patient_id` | Subject. Rows sharing it are repeat samples of one subject |
| `panel` | Your own note, not used. Panels are found from the channels; `--panel-optional-markers` keeps files together that differ in a few markers |
| `timepoint` | Visit or draw |
| `is_control` | `TRUE` for unstained and FMO tubes, `FALSE` for samples. Write it on every row: a sheet without it declares no controls |
| `fmo_for` | Markers an FMO tube lacks, comma-separated |
| `control_group` | Limits a control to the samples with the same value (a batch or reagent lot) |
| `blood_volume_ml` | Volume of this draw; with `--total-counts` adds `cells_per_ml` |
| `anchor` | `TRUE` for a batch anchor: cells of one donor, stained and measured again in every batch. Gated and embedded, kept out of every statistic |
| `anchor_set` | Names the donor set, for example `A` and `B`. The maps of `--batch-method anchor` are learned from `A` and tested on the others |
| `cohort` | Usual group column; any column can be the group (`--group-column`) |
| `sex`, `age_years`, `date_of_birth`, `height_cm`, `weight_kg`, `infection_focus` | Subject attributes |
| `wbc_per_ul` | White cell count; adds `cells_per_ul` per population |
| `count.<Population>` | Externally measured absolute count, cells/uL, for that population |
| anything else | Kept as a study variable for `--group-column`, `--batch-column`, `--covariates`, `--clinical-columns` |

Rules:

- Every FCS file needs a row. A file missing from the sheet stops the
  run.
- Rows of one subject must agree on subject attributes. A blank is
  filled from the other rows; a conflict stops the run and is named.
- English and German headers and values are recognised (`Geschlecht`,
  `Patient ID`, `m`/`w`). Add your own under `metadata:` in the config.
- Age is derived from `date_of_birth` against `--reference-date`; set a
  fixed date so ages do not change between runs.

| Error | Fix |
|----|----|
| `these input files are not in the sample sheet` | Add rows, or regenerate with `--write-samples` |
| `conflicting values for the same subject` | Make the named rows agree |
| `duplicate file entries` | One row per file |
| `must contain a 'file' column` | Add it |
| `--samples supersedes ...` | Remove `--sample-map`, `--patient-table` or `--absolute-counts` |

The older three-file input still works and cannot be combined with
`--samples`:

| Option | File |
|----|----|
| `--sample-map` | file, sample, patient, group, `is_control`, `fmo_for`, `control_group` (template: `--write-sample-map`) |
| `--patient-table` | subject attributes keyed by patient, including `wbc_per_ul` and optional `wbc_cv` |
| `--absolute-counts` | counts, wide (row 1 population names, column 1 sample or file); `.xlsx`, `.csv` or `.tsv` |

## Config

``` bash
docker run --rm -v "$PWD/data:/data" \
  cyraven:1.0.0 --write-template /data/analysis.yaml
```

Only `populations:` is required. A section left out uses its default,
which the run log names. A command-line flag wins over the same setting
in the config.

| Section | Holds |
|----|----|
| `populations:` | each population’s marker rule |
| `samples:` | which sheet column is the group, batch and clinical variables; count unit |
| `thresholds:` | a fixed cut or tail side for one marker in every sample |
| `sample_overrides:` | one sample’s cut for one marker, with who and why |
| `functional_blocks:` | markers measured inside populations |
| `ratios:` | ratios of two populations |
| `gating:` | staining QC limits and singlet band width |
| `metadata:` | extra header spellings and value translations |
| `colors:` | figure colours |

### Populations

``` yaml
populations:
  CD4 T cells:
    CD3: above
    CD4: above
    CD8: below
  Classical monocytes:
    CD14: above
    CD16: below
  Non-classical monocytes:
    CD14: intermediate
    CD16: above
    HLA-DR: above
    CD56: below
  NK cells:
    CD3: below
    CD14: below
    any_of:
      CD56: above
      CD16 without HLA-DR:
        CD16: above
        HLA-DR: below
  Tregs:
    parent: CD4 T cells
    CD25: above
    CD127: below
```

| Rule | Meaning |
|----|----|
| `above` | above this sample’s cut |
| `below` | below it |
| `intermediate` | between the cut and a second density minimum above it; UNAVAILABLE where there is none |
| `any_of:` | any one member; a member is one condition or a named group of conditions |
| `parent:` | the markers are cut on that population’s cells, not on all CD45+ cells; its conditions are inherited. A parent under 200 events gives no cut and the population is UNAVAILABLE there |
| `cuts_across: [A, B]` | this population shares cells with A and B legitimately (NKT-like cells across CD4 and CD8 T cells); their shared cells take the label with more conditions |
| `label: false` | counted in every table, but not used for the single label per cell |
| `pair: {markers: [CD14, CD16], toward: [high, low]}` | a cut along the diagonal of two markers, for populations that overlap on each marker alone and separate only on the two together; each sample’s angle is chosen within 40° of the declared direction at the deepest density valley (`pair_cuts.csv`, `pair_gates_*.png`) |
| `contour: {markers: [CD14, CD16], toward: [high, low]}` | the cells inside one cluster of a two-marker t-mixture fitted per sample (flowClust), the cluster nearest the declared side, gated at its 0.9 contour as openCyto’s `gate_flowclust_2d` does; for subsets that overlap without a density valley between them. Optional `level:` (default 0.9), `k:` (a number of clusters, or a range; default 1 to 4, chosen by BIC) and `nu:` (default estimated) (`contour_cuts.csv`, `contour_gates_*.png`) |

- Names must match `--list-channels` exactly. A population with a marker
  missing from the panel is UNAVAILABLE; an `any_of` member with a
  missing marker is dropped.
- Do not write `CD45: above`. Populations are already inside the CD45+
  gate; a second CD45 cut removes the CD45-dim cells (granulocytes in
  whole blood).
- Do not name a marker a parent gate has already applied.
- `SSC-A` can be used like a marker (`SSC-A: above` for granulocytes).
- A cell matching two definitions, neither inside the other, is labelled
  according to the kind of overlap (`definition_overlaps.csv`, column
  `kind`). When a third declared population is contained in both
  (Monocytes for classical and HLA-DR-low monocytes), they are subsets
  of one lineage cutting across each other, and the cell takes the one
  with more conditions. When none is, two lineages claim the cell (NK
  cells and non-classical monocytes), and it is labelled “Several
  definitions” (`--overlap-label conditions` gives the old
  most-conditions rule). `cuts_across:` declares a legitimate overlap
  where no common population is declared; `--ambiguous-label` labels
  every overlap “Several definitions”.
- A `pair:` cut standardises both markers (median and MAD) on the
  parent’s cells, projects them onto lines within 40° of the declared
  direction, and keeps the line with the deepest density valley. Without
  a valley, the line runs at the declared angle through the corner where
  the two markers’ own CD45+ cuts meet (source `pair_corner`, flagged
  for review): the tail rule needs a negative population, and a
  projection has none. Use it inside a `parent:` that holds only the two
  populations it separates (monocytes for CD14 against CD16). Its values
  are standardised per sample, so it is not in `thresholds_used.csv` and
  never takes part in peer cuts or drift checks.
- A `contour:` fits a mixture of bivariate t distributions to the
  parent’s cells in each sample (flowClust; Lo, Brinkman and Gottardo
  2008), with the number of clusters chosen by BIC and one tail weight
  estimated for all of them, and keeps the cluster nearest the declared
  side: the 90th percentile of the parent on a `high` marker, the 10th
  on a `low` one. Its cells are those inside the contour holding 90% of
  that cluster. Use it where subsets overlap with no valley between
  them, inside a `parent:` that holds only the cells to be split.
  `contour_cuts.csv` records each sample’s number of clusters
  (`k_at_max` when BIC took the largest tried: more were not tried, and
  the cluster kept can change with the range), the cluster’s centre and
  shape, and the share of the parent inside. The uncertainty analysis
  refits the mixture on resampled cells.
- Cells matching no definition are `Other CD45+`.

### Markers measured inside populations

``` yaml
functional_blocks:
  activation:
    markers: [CD69, HLA-DR, CD25]
    require: CD3            # populations defined with CD3: above
  exhaustion:
    markers: [LAG-3, TIM-3, PD-1]
    exclude: [Classical monocytes]
  CD33 on myeloid cells:
    markers: [CD33]
    populations: [Granulocytes, Monocytes]
```

Each block reports median intensity and percent positive per population
and tests them between groups. Percent positive uses a cut derived
inside each population. Scope: `populations:`, else `require:`, else all
but `exclude:`. A marker is never read inside a population its own cut
defines. Declaring this section replaces the built-in blocks
([`?default_functional_blocks`](https://bhagesh-h.github.io/cyRAVEN/reference/default_functional_blocks.md)).

### Ratios

``` yaml
ratios:
  cd4_cd8:
    label: "CD4:CD8 ratio"
    numerator: CD4 T cells
    denominator: CD8 T cells
```

Written to `population_ratios.csv` and tested like a frequency. No
default.

### Sample sheet roles

``` yaml
samples:
  group_column: cohort
  batch_column: acquisition_date
  clinical_columns: [sofa, survival_28d, crp]
  count_unit: cells/uL        # or cells/mL, divided by 1000
```

### QC limits

``` yaml
gating:
  staining_qc:
    min_cd45_pct_of_live: 5
    min_live_pct_of_singlets: 80
  singlet_band:
    mad_k: 3
```

### Metadata and colours

``` yaml
metadata:
  column_map:
    cohort: [cohort, Kohorte, Gruppe, Arm]
  value_translations:
    sex: {m: male, w: female}
colors:
  reference_group: "#0a7d4a"
```

Every colour key:
`system.file("examples", "colors_template.yaml", package = "cyRAVEN")`.

## Controls, compensation and counts

### Unstained and FMO tubes

Add them as rows of the sheet: `is_control = TRUE`, and for an FMO the
markers it lacks in `fmo_for`. A control is used as the reference for a
marker with no density minimum (its 99.5th percentile) and is left out
of every test. `fmo_agreement.csv` compares each derived cut with its
FMO.

| Option | Effect |
|----|----|
| `control_group` column | a control serves only the samples with the same value |
| `--fmo-sets-cut` | an FMO may lower a sample’s cut, so dim positives count as positive |
| `--discover-controls` | a sample failing staining QC may become the unstained reference when the sheet declares no control. Off: a stained sample used as reference removes the population above it |

### Compensation

The file’s `$SPILLOVER` matrix is applied by default; the log line says
`applying file $SPILLOVER`. Files without one are used as stored
(spectral, unmixed). To apply another matrix to every file, give a CSV:

``` bash
docker run --rm -v "$PWD/data:/data" --entrypoint Rscript cyraven:1.0.0 -e '
f  <- list.files("/data/fcs", "[.]fcs$", full.names = TRUE, recursive = TRUE)[1]
ff <- flowCore::read.FCS(f, transformation = FALSE)
sp <- Filter(Negate(is.null), flowCore::spillover(ff))[[1]]
write.csv(sp, "/data/spillover.csv", row.names = FALSE)'
```

    "FITC-A","PE-A","APC-A"
    1,0.034,0.002
    0.011,1,0.020
    0,0.005,1

One column per detector (`$PnN`), row *i* the spillover of detector
*i*’s dye into each detector, ones on the diagonal. A first column of
row names is allowed. The inverse (a compensation matrix) is refused.
Then add `--spillover /data/spillover.csv`.

| Option | Effect |
|----|----|
| `--spillover file.csv` | apply this matrix to every file instead of `$SPILLOVER` |
| `--single-stains dir/` | single-stain controls; writes `spillover_spreading_matrix.csv` and the checks of each control, `single_stain_controls.csv`. A file named `unstain*` or `autofluor*` is the unstained reference. Not analysed as samples |
| `--reference-spectra dir/` | AutoSpectral’s `fluorophore_database.csv` and `<instrument>_spectral_reference_library.csv`; writes `panel_spectral_complexity.csv`. Without it an installed AutoSpectral is used, then the libraries in the container images; with neither, skipped |

### Absolute counts

| Source | Input | Output |
|----|----|----|
| Counts per population (beads or volumetric) | `count.<Population>` columns in the sheet, cells/uL | `absolute_counts*.csv`, `absolute_counts_qc.png` |
| White cell count | `wbc_per_ul` column | `cells_per_ul` in `population_frequencies.csv` |
| Total yield per draw | `--total-counts yield.xlsx`, joined on `patient_id` and `timepoint` | `cells_absolute`; `cells_per_ml` with `blood_volume_ml` |

### Calibration beads

``` bash
docker run --rm \
  -v "$PWD/data:/data:ro" -v "$PWD/results:/results" -v "$PWD/beads:/beads:ro" \
  cyraven:1.0.0 \
  --dir /data/fcs --samples /data/samples.csv --config /data/analysis.yaml \
  --calibration-beads /beads/rainbow.fcs \
  --calibration-values /beads/lot.csv \
  --outdir /results
```

`lot.csv`: a `marker` column and one column per bead peak, or long form
(`marker`, `peak`, `value`), from the bead lot sheet. Every intensity is
then in the assigned units. Channels fitting below
`--calibration-min-r2` (0.98) stay in instrument units.

## Adjust the gating

Read `gating_qc.png` and `thresholds_used.csv`. The `source` column says
how each cut was placed:

| `source` | Placed by | Review |
|----|----|----|
| `valley`, `valley_s<k>` | density minimum between negative and positive (`s<k>`: smoothing step under `--adaptive-gates`) | no |
| `otsu` | Otsu’s split, `--adaptive-gates` | no |
| `tailgate`, `tailgate_upper`, `tailgate_lower` | no minimum: 3.5 robust SD above the main peak (below it with `tail: lower`) | yes |
| `quantile_fallback` | no minimum and no tail gate: a fixed percentile | yes |
| `count_background` | 10 ion counts, the CD45 cut of `--platform mass` without a usable minimum | yes |
| `control_q995`, `fmo_q995` | 99.5th percentile of the declared control | no |
| `peer_median` | median of the other samples’ cuts, `--peer-cuts` | yes |
| `config` | `thresholds:` in the config | no |
| `manual` | `sample_overrides:` in the config | no |

`peer_median`, `robust_z` and `scale_outlier` in the same table compare
each cut with the other samples of its panel; `scale_outlier` (z \> 3.5)
is the first to look at.

The common fixes, with the config entries, are in the Quick start under
*Adjust the gating*. All gating options:

| Option | Default | Effect |
|----|----|----|
| `--adaptive-gates` | off | try several smoothing widths, the tail rule and Otsu; keep the cut in the deepest gap |
| `--peer-cuts` | off | a sample that cannot place a cut the others can takes their median; each change in `gate_adjustments.csv` |
| `--auto-fix-gates` | off | skip a scatter, live or CD45 gate that found no minimum (it would keep a fixed share); implies `--peer-cuts` |
| `--transform` | `arcsinh` | `arcsinh`, `logicle` or `none` |
| `--cofactor` | derived per panel | fixed arcsinh cofactor |
| `--per-marker-cofactor` | off | one cofactor per marker |
| `--cofactor-from-all-events` | off | estimate the cofactor on all events, debris included |
| `--cofactor-from-first-sample` | off | estimate it from the first file only |
| `--logicle-m` | 4.5 | logicle decades |
| `--singlet-mad-k` | 3 | singlet gate width, in MADs below the FSC-H:FSC-A ridge |
| `--viability-marker` | auto | the viability dye’s name |
| `--viability-dead-side` | `upper` | `lower` for a live-cell dye such as calcein-AM |
| `--min-cd45-pct` | 5 | staining QC: minimum CD45+ percent of live cells |
| `--min-live-pct` | unset | staining QC: minimum live percent of single cells; unset, reported only |
| `--include-qc-failed` | off | keep samples that failed staining QC in every stage |
| `--keep-margin-events` | off | keep saturated events (capped at the declared range) instead of removing them; `margin_events.csv` counts them |
| `--fmo-sets-cut` | off | see Controls |

## Commands for common tasks

Each is the base command above plus these flags.

| Task | Flags |
|----|----|
| Compare groups | `--group-column cohort --reference-group "Healthy controls"` |
| Repeat samples per patient | `--paired-column patient_id --condition-column timepoint` (both required) |
| Clinical scores and outcomes | `--clinical-columns sofa,survival_28d,crp` |
| Adjust for covariates | `--covariates age,sex --reference-date 2025-01-01 --rank-ancova` |
| Several acquisition days | `--batch-column acquisition_date` |
| Correct the batch (embedding only) | `--batch-column acquisition_date --correct-batch` |
| The same with one donor measured in every batch | `--batch-column acquisition_date --correct-batch --batch-method anchor` |
| Every figure per visit | `--split-by-timepoint` |
| Donors with missing visits | `--paired-column patient_id --condition-column timepoint --mixed-model` |
| Mass cytometry | `--platform mass`, with `--spillover /data/spill.csv` for a matrix measured on beads |
| Check the unmixing against the raw files | `--raw-files /data/raw` |
| Compare with FlowJo gates cell by cell | `--manual-membership /data/manual --manual-map /data/map.csv` |
| Populations the config does not list | `--cluster --explain-clusters` |
| Unsupervised analysis beside the declared one | `--cluster --explore` (output in `results/explore/`) |
| Let the two inform each other | `--cluster --explore --maybe-learn` |
| No config yet | `--explore-only`, no `--samples` or `--config` |
| Rare populations in the UMAP | `--subsample rare` |
| Gates for FlowJo or the instrument | `--export-gates --flowjo-export` |
| The cells left after each step, as FCS files | `--export-filtered-fcs all`, or only some: `singlets,live,cd45`. The final CD45+ cells are written without the option |
| The gated cells in CATALYST, Spectre or cyCONDOR | `--export-catalyst`, `--export-spectre`, `--export-cycondor` |
| Labels from another tool | `--external-labels /data/labels.csv --export-gates` |
| Count-model test beside the rank tests | `--edger` |
| Less memory | `--max-events-per-file 300000 --cells-per-sample 6000 --max-cells 150000 --no-session --export-filtered-fcs none` |
| Faster | `--threads 8 --read-threads 4 --no-session --umap-fast --export-filtered-fcs none` |
| Record a reference run | `--write-baseline /results/baseline.rds` |
| Test a later run against it | `--baseline /prev/baseline.rds --fail-on-drift` (mount the earlier results at `/prev`) |
| Work on the source | `-v "$PWD:/src:ro" -e CYRAVEN_SOURCE=/src` before the image name |

Run one analysis at a time. A run killed for memory exits 137 and writes
no report.

From R, the same options are list elements with `_` for `-`:

[`library`](https://rdrr.io/r/base/library.html)`(`[`cyRAVEN`](https://bhagesh-h.github.io/cyRAVEN/)`)`` `[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(`[`list`](https://rdrr.io/r/base/list.html)`(`` `` dir ``=`` ``"data/fcs"``, recursive ``=`` ``TRUE``, outdir ``=`` ``"results"``,`` `` samples ``=`` ``"data/samples.csv"``, config ``=`` ``"data/analysis.yaml"``,`` `` group_column ``=`` ``"cohort"``, reference_group ``=`` ``"Healthy controls"``)``)`

`check_only = TRUE` is `--check`.

## Options that change reported numbers

Off by default. Each is recorded in `run_manifest.txt`; say so when you
report a result.

| Option | Changes | Read first |
|----|----|----|
| `--transform logicle`, `--per-marker-cofactor`, `--cofactor` | every threshold | `gating_qc.png` |
| `--adaptive-gates` | thresholds where another rule finds a deeper gap | `thresholds_used.csv` |
| `--peer-cuts`, `--auto-fix-gates` | the cuts and gates they replace or skip | `gate_adjustments.csv` |
| `--drop-unstable-events` | counts in affected files | `acquisition_qc_impact.csv` |
| `--peacoqc` | counts in files PeacoQC flags | `peacoqc_summary.csv` |
| `--subsample rare` | which cells are embedded | `sampling_weight` in `cells_umap.csv` |
| `--correct-batch` | marker values in the embedding and clustering | `batch_group_confounding.csv` |
| `--calibration-beads` | the units of every intensity | `calibration.csv` |
| `--max-events-per-file` | detection limits, in proportion | `lod_pct`, `loq_pct` |

## Every option

`docker run --rm cyraven:1.0.0 --help` prints them for the installed
version.

### Input and templates

| Option | Default | Effect |
|----|----|----|
| `--dir` | none | folder of FCS files |
| `--files` | none | comma-separated paths, or a quoted glob |
| `--recursive` | off | search subfolders |
| `--pattern` | `[.]fcs$` | file name regex |
| `--exclude` | compensation controls | path regex to drop; `''` keeps all |
| `--max-events-per-file` | all | events read per file, sampled evenly |
| `--platform` | `fluorescence` | `mass` for mass cytometry, see [Mass cytometry](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.html#mass-cytometry-cytof) |
| `--outdir` | `results` | output folder |
| `--samples` | none | sample sheet |
| `--config` | built-in | config YAML |
| `--demo DIR` |  | write the demo cohort and exit |
| `--write-samples FILE` |  | write a sheet covering every file and exit |
| `--write-template FILE` |  | write the annotated config template and exit |
| `--write-sample-map FILE` |  | write a three-file-format sample map and exit |
| `--write-config FILE` |  | derive cofactors and cuts, write them as YAML and exit; needs `--outdir`. Its `thresholds_derived` are not read by any run |
| `--list-channels` | off | list channels and the names to use, and exit |
| `--check` | off | validate inputs from headers only, and exit |
| `--ignore-channels` | none | channels to drop before anything else |
| `--panel-optional-markers` | none | markers that do not define the panel |
| `--reference-date` | today | date for age from date of birth |
| `--sample-map`, `--patient-table`, `--absolute-counts` | none | three-file input |
| `--total-counts` | none | total yield per draw |
| `--spillover` | none | spillover CSV for every file; with `--platform mass`, one measured on single-stained beads |
| `--raw-files` | none | folder with the raw files of unmixed spectral data; writes `unmixing_residual.png`, see [Checking the unmixing](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.html#checking-the-unmixing-against-the-raw-files) |
| `--single-stains` | none | single-stain folder for the spreading matrix |
| `--reference-spectra` | installed AutoSpectral, or the container’s copy | library spectra for the expected spreading |
| `--calibration-beads`, `--calibration-values`, `--calibration-min-r2` | none, none, 0.98 | bead calibration |

### Gating

See [Adjust the gating](#adjust-the-gating).

### Uncertainty and detection limits

| Option | Default | Effect |
|----|----|----|
| `--no-uncertainty` | off | skip gate uncertainty and detection limits |
| `--uncertainty-boot` | 100 | bootstrap replicates per cut (50 or more) |
| `--uncertainty-max-events` | 20000 | events per replicate; larger parents are resampled m-out-of-n and rescaled |
| `--lod-events` | 20 | events below which a population is not detected |
| `--loq-events` | 50 | events below which it is detected but not quantified |

### Acquisition quality

| Option | Default | Effect |
|----|----|----|
| `--no-acquisition-qc` | off | skip the stability check over time |
| `--acquisition-bins` | 40 | time intervals per file |
| `--acquisition-mad-k` | 5 | robust z that flags an interval |
| `--drop-unstable-events` | off | remove flagged intervals |
| `--peacoqc` | off | remove events PeacoQC flags (needs the PeacoQC package and a Time channel) |
| `--no-spreading` | off | skip the spillover spreading report |
| `--spreading-max-samples` | 8 | samples used for it |

### Embedding and clustering

| Option | Default | Effect |
|----|----|----|
| `--cells-per-sample` | 20000 | cells per sample in the UMAP |
| `--max-cells` | 200000 | total cap; samples below the common level keep all their cells |
| `--no-equalise` | off | do not cap every sample at the lower-quartile count |
| `--umap-markers` | lineage list | markers for the UMAP |
| `--umap-markers-all` | off | every eligible marker |
| `--umap-scale` | `auto` | `none`, `range`, `robust`, `zscore`; `auto` is `none` under logicle or per-marker cofactors, else `range` |
| `--n-neighbors` | 30 | UMAP neighbours |
| `--min-dist` | 0.3 | UMAP minimum distance |
| `--umap-fast` | off | parallel UMAP optimisation; different coordinates |
| `--subsample` | `uniform` | `rare` weights by inverse density |
| `--save-umap-model`, `--umap-model` | none | save a model, or project into a saved one |
| `--threads` | all cores | UMAP and bootstrap threads |
| `--read-threads` | 1 | files read at once; memory scales with it |
| `--cluster` | off | FlowSOM clustering and its agreement with the gates |
| `--cluster-k`, `--cluster-grid` | 12, 10 | metaclusters, SOM grid side |
| `--auto-subcluster-k` | off | subclusters per population by silhouette |
| `--explain-clusters` | off | two-marker gates for clusters no population covers; needs `--cluster` |
| `--explain-max-clusters`, `--explain-max-depth` | 4, 4 | limits for it |

### Explore mode

| Option | Default | Effect |
|----|----|----|
| `--explore` | off | unsupervised analysis of all single cells, in `explore/` |
| `--explore-only` | off | only that; needs no sheet or config |
| `--maybe-learn` | off | explore uses the declared cuts; the declared run gets `spec_gaps.csv` |
| `--explore-k`, `--explore-qc-k`, `--explore-grid` | 20, 20, 10 | clusters, QC clusters, SOM grid side |
| `--explore-neighbors`, `--explore-min-dist` | 30, 0.1 | its UMAP |
| `--explore-cells-per-sample`, `--explore-max-cells` | 6000, 150000 | its cell caps |
| `--explore-markers`, `--explore-exclude` | all eligible, none | its channels |
| `--no-explore-qc`, `--explore-keep-dead` | off, off | skip its debris and dead-cell screen, or keep dead cells |
| `--no-explore-equalise` | off | do not equalise cells per sample after its QC |
| `--explore-min-retained` | 0.05 | ignore a QC that keeps less than this share |
| `--no-explore-spec` | off | skip `explore_suggested_spec.yaml` |

### External labels and export

| Option | Default | Effect |
|----|----|----|
| `--external-labels` | none | CSV: sample, event number in the file (from 1), label |
| `--external-max-labels` | 6 | labels gated |
| `--transfer-max-donors`, `--transfer-max-cells` | 8, 20000 | leave-one-donor-out folds, cells per fold |
| `--export-gates` | off | Gating-ML 2.0 and vertex tables for learned gates; per sample, the declared populations’ gates (`declared_gates/`) |
| `--export-cell-labels` | off | every gated event’s labels, `cell_labels.csv.gz` |
| `--export-filtered-fcs` | `cd45` | the events left after a step as FCS files, in `filtered_fcs/`: any of `margins`, `acquisition`, `leukocytes`, `singlets`, `live`, `cd45`, `populations`, or `all`; `none` writes no files |
| `--filtered-values` | `stored` | values in those files: `stored` (as in the original, with its spillover matrix) or `compensated` (linear, the matrix removed) |
| `--export-catalyst` | off | CD45+ cells for CATALYST, in `catalyst/<panel>/`: compensated FCS files, `panel.csv`, `md.csv`, and `cyraven_sce.rds` |
| `--export-spectre` | off | CD45+ cells for Spectre, in `spectre/<panel>/`: one CSV per sample and `sample_table.csv` |
| `--export-cycondor` | off | CD45+ cells as the object cyCONDOR works on, `cycondor/<panel>/cyraven_fcd.rds` |
| `--flowjo-export` | off | UMAP-annotated FCS |
| `--flowjo-outdir`, `--flowjo-no-concat`, `--flowjo-no-groups` | `<outdir>/flowjo`, off, off | its folder and files |

### Statistics

| Option | Default | Effect |
|----|----|----|
| `--group-column`, `--reference-group` | `cohort`, first | groups and the reference |
| `--min-group-n` | 3 | smallest group tested |
| `--no-group-tests` | off | keep the grouping, test nothing |
| `--p-adjust-display` | `raw` | p shown in figures: `raw` or `BH` (both in the CSVs) |
| `--covariates` | `age,sex` | confounders screened |
| `--rank-ancova` | off | covariate-adjusted rank ANCOVA |
| `--clinical-columns` | none | sheet columns tested against every population |
| `--paired-column`, `--condition-column` | none | paired design |
| `--mixed-model` | off | mixed-effects abundance model for repeated measures; donors with missing visits stay in. Needs `--paired-column` and `--condition-column` |
| `--mixed-random` | none | one more random effect, for example the acquisition day |
| `--mixed-bootstrap` | 199 | bootstrap samples for its p-value; the smallest p is 1/(n+1) |
| `--state-test` | `rank` | marker state test: `rank` or `limma` |
| `--edger` | off | edgeR abundance test |
| `--edger-test`, `--edger-norm`, `--edger-nested` | `lrt`, `none`, off | `ql` test, `TMM` normalisation, patient block |
| `--no-differential-state`, `--no-compositional`, `--no-parametric`, `--no-confounding`, `--no-threshold-drift` | off | skip that analysis |
| `--manual-frequencies`, `--manual-map` | none | compare with manual gating (CSV: `sample_id`, `population`, `percent`, `parent`); writes `manual_agreement.csv` |
| `--manual-membership` | none | compare with manual gates cell by cell, see [FlowJo workspace](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.html#comparing-with-a-flowjo-workspace-cell-by-cell) |

### Batch

| Option | Default | Effect |
|----|----|----|
| `--batch-column` | `$DATE` where it varies | batch column |
| `--correct-batch` | off | align markers across batches (embedding and clustering only) |
| `--batch-method` | `quantile` | `quantile`, `cluster`, or `anchor` (maps learned from the samples marked `anchor`; not refused when batch and group overlap) |
| `--batch-cluster-k` | 10 | clusters for `cluster` |
| `--batch-max-cramers-v` | Cohen’s large | refuse correction above this batch-group association |
| `--batch-pooled-goal` | off | align to all cells pooled |
| `--force-batch-correction` | off | correct even when refused |

### Baseline, report and session

| Option | Default | Effect |
|----|----|----|
| `--write-baseline`, `--baseline` | none | record a run, test a later one against it |
| `--fail-on-drift` | off | exit non-zero on drift, after all output is written |
| `--no-report` | off | skip `report.html` |
| `--report-images` | `embed` | `link` keeps figures as files beside the report |
| `--no-miflowcyt` | off | skip `miflowcyt.md` |
| `--other` | off | draw `Other CD45+` on the UMAPs |
| `--no-heatmaps`, `--no-marker-group-umaps` | off | skip those figures |
| `--split-by-timepoint` | off | figures per visit |
| `--overlap-label` | `ambiguous` | cells claimed by two competing definitions: `ambiguous` labels them “Several definitions”, `conditions` gives the one with more conditions |
| `--ambiguous-label` | off | label every overlap of definitions not nested “Several definitions”, cross-cutting subsets included |
| `--allow-bead-controls` | off | use a declared control whose scatter is as tight as beads (`scatter_core.csv`); refused by default |
| `--no-session` | off | skip `session_state.RData` (large, slow, no results depend on it) |
| `--keep-exprs` | off | keep expression matrices in the session |
| `--seed` | 42 | random seed |

Logging: `options(cyRAVEN.verbose = "none")`, `"inform"` (default) or
`"debug"`.
