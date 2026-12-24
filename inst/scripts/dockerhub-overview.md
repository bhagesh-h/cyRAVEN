<!--
Source of truth for the Docker Hub description at
https://hub.docker.com/r/bhagesh/cyraven

Two fields on Docker Hub:
  Short description  the one line below the repository name, 100 characters
  Full description   everything under the "Overview" heading, Markdown

To update: edit this file, then either paste the two sections into the web UI, or
PATCH them (needs jq and a Docker Hub personal access token in $DH_TOKEN):

  jq -n --arg d "$SHORT" --arg f "$FULL" '{description:$d, full_description:$f}' \
    | curl -sS -X PATCH -H "Authorization: Bearer $DH_TOKEN" \
        -H "Content-Type: application/json" --data-binary @- \
        https://hub.docker.com/v2/repositories/bhagesh/cyraven/

Keep it in step with README.md. The short description has a 100-character limit.

Every code block holds ONE command. A reader copies a block whole, and a block
holding four commands runs all four back to back with no chance to read what the
first one said.
-->

## Short description

Flow, spectral and mass cytometry: per-sample gates, uncertainty, donor-level statistics.

## Full description

# cyRAVEN

Gates every FCS file separately and writes population frequencies, marker
expression, a UMAP and group statistics into one `report.html`. Every frequency
carries the uncertainty of its cuts and of its event count.

- **Source:** https://github.com/bhagesh-h/cyRAVEN
- **Documentation:** https://bhagesh-h.github.io/cyRAVEN/
- **Licence:** GPL-3

## Tags

| Tag | Contents |
|---|---|
| `0.99.0` | cyRAVEN 0.99.0, rebuilt when a fix is released |
| `0.99.0-<commit>` | one build, fixed to the commit it was built from. Pin this for anything you publish |
| `latest` | the newest image |
| `1.0.0`, `1.0.0-<commit>` | older builds, from before the version was renumbered to 0.99.0 |

`linux/amd64`, 875 MB unpacked. R 4.4.3, a dated CRAN snapshot, Bioconductor 3.20.
A run needs no network and nothing but your files.

## Demo

```bash
docker pull bhagesh/cyraven:0.99.0
```

```bash
docker run --rm -v "$PWD:/w" bhagesh/cyraven:0.99.0 --demo /w/demo
```

```bash
docker run --rm -v "$PWD/demo:/data:ro" -v "$PWD/results:/results" bhagesh/cyraven:0.99.0 --dir /data/fcs --samples /data/samples.csv --config /data/panel.yaml --group-column cohort --reference-group "GvHD grade 1" --outdir /results
```

Open `results/report.html`. Only one of the demo's five patients is in grade 1,
so the groups are drawn but not tested.

## Read the results

Files are in `results/<step>/<format>/`, for example
`02_gating/csv/thresholds_used.csv`. `report.html` and the `.rds`, `.gz` and
`.uwot` files are at the top.

| Open | For |
|---|---|
| `report.html` | all figures and tables |
| `02_gating/png/gating_qc.png` | every cut in every sample; check this first |
| `02_gating/csv/thresholds_used.csv` | each cut and how it was placed (`source`) |
| `03_qc/csv/staining_qc.csv` | samples that failed QC, and why |
| `04_populations/csv/population_frequencies.csv` | percent of CD45+ cells, with uncertainty |
| `08_statistics/csv/group_comparison_stats.csv` | group tests, one value per sample |
| `10_filtered_fcs/fcs/06_cd45/` | the cells every result is based on, one FCS file per sample |

Which step writes which folder, and the tools each step uses:
https://github.com/bhagesh-h/cyRAVEN/blob/main/PIPELINE.md

## Your data

Put the FCS files in `data/fcs/` (uncompensated values with their
`$SPILLOVER` matrix, or unmixed spectral values; marker names in `$PnS`).

Marker names to use in the config:

```bash
docker run --rm -v "$PWD/data:/data:ro" bhagesh/cyraven:0.99.0 --dir /data/fcs --recursive --list-channels
```

Sample sheet, one row per file; fill in `patient_id`, `cohort`, `is_control`:

```bash
docker run --rm -v "$PWD/data:/data" bhagesh/cyraven:0.99.0 --dir /data/fcs --recursive --write-samples /data/samples.csv
```

Config template; edit `populations:`:

```bash
docker run --rm -v "$PWD/data:/data" bhagesh/cyraven:0.99.0 --write-template /data/analysis.yaml
```

Check, then run without `--check`:

```bash
docker run --rm -v "$PWD/data:/data:ro" -v "$PWD/results:/results" bhagesh/cyraven:0.99.0 --dir /data/fcs --recursive --samples /data/samples.csv --config /data/analysis.yaml --group-column cohort --reference-group "Healthy controls" --outdir /results --check
```

Compensation, gating adjustments and every option:
https://bhagesh-h.github.io/cyRAVEN/ and
https://bhagesh-h.github.io/cyRAVEN/articles/options.html

Paths in flags are inside the container; `--outdir` must be in a mounted
folder. PowerShell: `${PWD}`. Git Bash: prefix `MSYS_NO_PATHCONV=1`.

## Singularity or Apptainer

```bash
apptainer pull cyraven.sif docker://bhagesh/cyraven:0.99.0
```

```bash
mkdir -p results
```

```bash
apptainer run --bind "$PWD/data:/data:ro,$PWD/results:/results" cyraven.sif --dir /data/fcs --recursive --samples /data/samples.csv --config /data/analysis.yaml --group-column cohort --reference-group "Healthy controls" --outdir /results
```

Every `docker run` above works this way: `--bind` for `-v`, `cyraven.sif` for the
image name.

## Version and options

Every option, under the logo and the version:

```bash
docker run --rm bhagesh/cyraven:0.99.0 --help
```

Package and R versions:

```bash
docker run --rm --entrypoint Rscript bhagesh/cyraven:0.99.0 -e 'cat(as.character(packageVersion("cyRAVEN")), R.version.string)'
```

## Build it yourself

```bash
git clone https://github.com/bhagesh-h/cyRAVEN.git
```

```bash
cd cyRAVEN
```

```bash
docker build -f inst/scripts/Dockerfile -t cyraven:0.99.0 .
```

The build ends by running `--help` and a runtime self-check, so a broken image
fails at build time.

## Notes

- Run one container at a time; a run killed for memory writes no report.
- A failed run still writes `report.html`, with the error first.
