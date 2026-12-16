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
- **Manual as one PDF:** https://bhagesh-h.github.io/cyRAVEN/cyRAVEN-manual.pdf
- **Licence:** GPL-3

## Tags

| Tag | Contents |
|---|---|
| `1.0.0` | cyRAVEN 1.0.0. Pin this for anything you publish |
| `latest` | the most recent release |

`linux/amd64`, 513 MB unpacked. R 4.4.3, a dated CRAN snapshot, Bioconductor 3.20.
A run needs no network and nothing but your files.

**Pulled `1.0.0` before the tag was republished?** The earlier image could use
a stained sample as the unstained reference when the sheet had no `is_control`
column. If most `source` values in `thresholds_used.csv` read `control_q995`,
re-pull and re-run.

## Demo

```bash
docker pull bhagesh/cyraven:1.0.0
```

```bash
docker run --rm -v "$PWD:/w" bhagesh/cyraven:1.0.0 --demo /w/demo
```

```bash
docker run --rm -v "$PWD/demo:/data:ro" -v "$PWD/results:/results" bhagesh/cyraven:1.0.0 --dir /data/fcs --samples /data/samples.csv --config /data/panel.yaml --group-column cohort --reference-group "GvHD grade 1" --outdir /results
```

Open `results/report.html`.

## Your data

Put the FCS files in `data/fcs/` (uncompensated values with their
`$SPILLOVER` matrix, or unmixed spectral values; marker names in `$PnS`).

Marker names to use in the config:

```bash
docker run --rm -v "$PWD/data:/data:ro" bhagesh/cyraven:1.0.0 --dir /data/fcs --recursive --list-channels
```

Sample sheet, one row per file; fill in `patient_id`, `cohort`, `is_control`:

```bash
docker run --rm -v "$PWD/data:/data" bhagesh/cyraven:1.0.0 --dir /data/fcs --recursive --write-samples /data/samples.csv
```

Config template; edit `populations:`:

```bash
docker run --rm -v "$PWD/data:/data" bhagesh/cyraven:1.0.0 --write-template /data/analysis.yaml
```

Check, then run without `--check`:

```bash
docker run --rm -v "$PWD/data:/data:ro" -v "$PWD/results:/results" bhagesh/cyraven:1.0.0 --dir /data/fcs --recursive --samples /data/samples.csv --config /data/analysis.yaml --group-column cohort --reference-group "Healthy controls" --outdir /results --check
```

Compensation, gating adjustments and every option:
https://bhagesh-h.github.io/cyRAVEN/ and
https://bhagesh-h.github.io/cyRAVEN/articles/cyRAVEN.html

Paths in flags are inside the container; `--outdir` must be in a mounted
folder. PowerShell: `${PWD}`. Git Bash: prefix `MSYS_NO_PATHCONV=1`.

## Singularity or Apptainer

```bash
apptainer pull cyraven.sif docker://bhagesh/cyraven:1.0.0
```

```bash
mkdir -p results
```

```bash
apptainer run --bind "$PWD/data:/data:ro,$PWD/results:/results" cyraven.sif --dir /data/fcs --recursive --samples /data/samples.csv --config /data/analysis.yaml --group-column cohort --reference-group "Healthy controls" --outdir /results
```

Every `docker run` above works this way: `--bind` for `-v`, `cyraven.sif` for the
image name.

## Version check

```bash
docker run --rm --entrypoint Rscript bhagesh/cyraven:1.0.0 -e 'cat(as.character(packageVersion("cyRAVEN")), R.version.string)'
```

## Build it yourself

```bash
git clone https://github.com/bhagesh-h/cyRAVEN.git
```

```bash
cd cyRAVEN
```

```bash
docker build -f inst/scripts/Dockerfile -t cyraven:1.0.0 .
```

The build ends by running `--help` and a runtime self-check, so a broken image
fails at build time.

## Notes

- Run one container at a time; a run killed for memory writes no report.
- A failed run still writes `report.html`, with the error first.
