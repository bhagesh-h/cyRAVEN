# Gallery

The main figures of an analysis of public data, with what to check in
each. Figures are reduced in size; the two largest are cropped.

## The data and the command

Sections 1 to 6 use blood cells (PBMC) of **five people living with HIV
and five controls**, stained with 27 markers and measured on one day on
a BD LSRFortessa. The files hold 9,049 to 412,286 events.

- Files: [Figshare
  25351981](https://doi.org/10.6084/m9.figshare.25351981), folder
  `cyCONDOR_reproducibility/Figure 6 - Data Projection/data_and_envs`,
  subfolders `fcs_train` and `fcs_test`
- First published in Knoll and others, 2023, *Front Immunol*
  [14:1275136](https://doi.org/10.3389/fimmu.2023.1275136). Files
  released with Kröger and others, 2024, *Nat Commun*
  [15](https://doi.org/10.1038/s41467-024-55179-w)

The authors had already removed debris, doublets and dead cells and
applied the compensation. The panel has no CD45, so “CD45+” in the
figures means every cell that passed the gates.

Save the sample sheet as `samples.csv`:

    file,sample_id,patient_id,cohort
    ID1.fcs,ID1,ID1,Control
    ID2.fcs,ID2,ID2,HIV
    ID3.fcs,ID3,ID3,Control
    ID4.fcs,ID4,ID4,HIV
    ID5.fcs,ID5,ID5,Control
    ID6.fcs,ID6,ID6,HIV
    ID7.fcs,ID7,ID7,Control
    ID8.fcs,ID8,ID8,HIV
    ID9.fcs,ID9,ID9,Control
    ID10.fcs,ID10,ID10,HIV

The population definitions (`panel.yaml`)

``` yaml
# PBMC of people living with HIV and controls, 27 markers, LSRFortessa.
# Standard definitions.
populations:
  T cells:
    CD3: above
    CD19: below
    CD14: below
  CD4 T cells:
    parent: T cells
    CD4: above
    CD8: below
  CD8 T cells:
    parent: T cells
    CD8: above
    CD4: below
  Naive CD4 T cells:
    parent: CD4 T cells
    CD45RA: above
    CD27: above
  Memory CD4 T cells:
    parent: CD4 T cells
    CD45RA: below
  # Written out in full rather than with parent:, so that CD27 is cut on all
  # cells, where it has a clear gap in every donor. Inside CD8 T cells it does not.
  CD27+ CD8 T cells:
    CD3: above
    CD19: below
    CD14: below
    CD8: above
    CD4: below
    CD27: above
  CD27- CD8 T cells:
    CD3: above
    CD19: below
    CD14: below
    CD8: above
    CD4: below
    CD27: below
  B cells:
    CD3: below
    CD19: above
    CD14: below
  Naive B cells:
    CD3: below
    CD19: above
    CD14: below
    IgD: above
    CD27: below
  Memory B cells:
    CD3: below
    CD19: above
    CD14: below
    CD27: above
  NK cells:
    CD3: below
    CD19: below
    CD14: below
    CD56: above
  Classical monocytes:
    CD3: below
    CD19: below
    CD14: above
  Non-classical monocytes:
    CD3: below
    CD19: below
    CD14: below
    CD56: below
    CD16: above
    HLA-DR: above
  Plasmacytoid dendritic cells:
    CD3: below
    CD19: below
    CD14: below
    CD11c: below
    "CD123 (IL3RA)": above
    HLA-DR: above

functional_blocks:
  T cell activation:
    markers: [CD38, HLA-DR]
    populations: [CD4 T cells, CD8 T cells]
  T cell ageing and exhaustion:
    markers: [CD57, PD-1, "CD127 (IL7RA)"]
    populations: [CD4 T cells, CD8 T cells]

ratios:
  cd4_cd8:
    label: "CD4:CD8 ratio"
    numerator: CD4 T cells
    denominator: CD8 T cells
```

Put both files into the folder that holds `fcs_train` and `fcs_test`,
open a terminal there and run one of these:

``` bash
# Docker
docker run --rm \
  -v "$PWD:/data:ro" -v "$PWD/results:/results" \
  bhagesh/cyraven:1.0.0 \
  --dir /data --recursive --samples /data/samples.csv --config /data/panel.yaml \
  --group-column cohort --reference-group Control \
  --adaptive-gates --auto-fix-gates --cluster \
  --outdir /results
```

``` bash
# Singularity or Apptainer
mkdir -p results
apptainer run --bind "$PWD:/data:ro,$PWD/results:/results" cyraven.sif \
  --dir /data --recursive --samples /data/samples.csv --config /data/panel.yaml \
  --group-column cohort --reference-group Control \
  --adaptive-gates --auto-fix-gates --cluster \
  --outdir /results
```

`--auto-fix-gates` matters here: the debris is already gone, so the
scatter gate finds no gap, and the option skips that gate instead of
cutting into the cells. Runs use a fixed seed (42), so the figures can
be reproduced.

To try cyRAVEN without a download, use `--demo` as in the [Quick
start](https://bhagesh-h.github.io/cyRAVEN/index.html#quick-start).

## 1. Gates

### recon_diagnostics.png

The scatter gate and the main marker densities of each sample. Cropped
here to the first four samples.

![Forward against side scatter with the gate outlined, above the marker
densities, for four samples](figures/hiv_recon_diagnostics.png)

**Check:** the outline holds the cells and leaves debris out. **Here:**
lymphocytes and monocytes are both inside, and no debris is left to
remove.

### gating_qc/, gating_qc.png

Every cut on the cells it was derived from. `gating_qc.png` has all
samples in one image; the folder has one page per sample, as shown here
for ID4.

![Densities of 17 markers in one sample, each with its cut as a dashed
line and the way it was derived](figures/hiv_gating_qc_ID4.png)

**Check:** cuts lie in the gaps. A red cut found no gap and needs a
look. **Here:** 131 of 170 cuts needed no review (116 in a gap, 15 by
Otsu’s method). The other 39 are mostly CD123, PD-1 and CD127, which
have no clear gap. CD4 shows three peaks: negative cells, monocytes with
a little CD4, and CD4 T cells.

## 2. Precision and counts

### frequency_uncertainty.png

Each sample’s frequency with the uncertainty that comes from its cuts.

![Population frequency per sample, coloured by group, with a bar for the
uncertainty from the cuts](figures/hiv_frequency_uncertainty.png)

**Check:** bars are shorter than the spread between samples. **Here:**
true for all 14 populations; most bars are hidden by their point.

### uncertainty_budget.png

Which cut causes each population’s uncertainty.

![Stacked contribution of each marker cut to the uncertainty of every
population](figures/hiv_uncertainty_budget.png)

**Check:** one long bar names the cut to inspect first. **Here:**
CD45RA, for naive and memory CD4 T cells. It adds about 0.3 percentage
points, against group differences of several points.

### detection_limits.png

Samples per population above the limits of detection and quantification.

![Number of samples per population whose count is quantifiable, only
detected, or below detection](figures/hiv_detection_limits.png)

**Check:** a population below the limit needs more events, not another
gate. **Here:** 138 of 140 values are quantifiable. The other two are
memory B cells (29 cells) and plasmacytoid dendritic cells (49) of ID6,
the smallest file.

## 3. Populations

### population_marker_heatmap.png

Marker intensity per population as a z-score. Outlined: markers the
definition requires.

![Heatmap of z-scored marker intensity across 14 populations, with
required markers outlined](figures/hiv_population_marker_heatmap.png)

**Check:** outlined tiles are red. Markers that are *not* outlined are
the real test, because the definition did not force them. **Here:** NK
cells carry CD16 and CD57, and monocytes carry CD11c, without being
defined by them.

### population_mfi_heatmap_by_group.png

Median intensity in instrument units, one panel per group on one colour
scale. `population_mfi_heatmap.png` is the same over all samples.

![Median fluorescence intensity per population and marker, side by side
for controls and people with
HIV](figures/hiv_population_mfi_heatmap_by_group.png)

**Check:** compare values only between runs with the same instrument
settings. **Here:** the CD57 median of CD27- CD8 T cells is 456 in
controls and 29,000 in HIV.

### population_mfi_dotplot.png

Size is the percentage of positive cells. Colour is the median intensity
of all cells in the population, from dark (low) to yellow (high) within
each marker.

![Dot plot of percent positive cells as size and median intensity as
colour per population and
marker](figures/hiv_population_mfi_dotplot.png)

**Check:** a large yellow dot is a population in which most cells carry
the marker strongly. A large dark dot is positive but dimmer than other
populations. With a small dot most cells are negative, so its colour
does not show how bright the few positive cells are.

### cohort_composition_heatmap.png

Each group’s share of every population, after giving both groups the
same number of cells.

![Heatmap of the share of each population that comes from controls and
from people with HIV](figures/hiv_cohort_composition_heatmap.png)

**Check:** 50% is an even split. Cells are pooled, so one donor can
cause a difference; confirm it in `group_comparison.png`. **Here:** 75%
of the CD27- CD8 T cells come from people with HIV. The row “CD4 T
cells” holds only the few cells that are neither naive nor memory.

## 4. Embedding

### umap_populations.png

The UMAP by population, with the names on the map.

![UMAP of 178,730 cells coloured by population with the population names
written on the map](figures/hiv_umap_populations.png)

**Check:** each population sits in one place. UMAP does not use the
gates, so this is an independent check of them. **Here:** T cells, NK
cells, B cells and monocytes form separate islands. 5.4% of the cells
fit no definition and are left out of the figure (`--other` draws them).

### umap_composition.png

The same map with each population’s definition, its share, its share per
group and the percentage of positive cells per marker.

![UMAP beside a table of each population's defining markers, share of
cells, share per group and percent positive per
marker](figures/hiv_umap_composition.png)

### umap_overview_by_group.png

By population, sample and donor, for all samples and per group.
`umap_overview.png` has the same without the split.

![UMAP split into all samples, controls and HIV, coloured by population,
sample and donor](figures/hiv_umap_overview_by_group.png)

**Check:** no island belongs to a single sample. If one does, look for a
staining problem first.

### umap_density_by_group.png

Where the cells of each group lie. `umap_density.png` pools the groups.

![Cell density on the UMAP for controls and for people with
HIV](figures/hiv_umap_density_by_group.png)

**Here:** people with HIV have more cells at the top of the CD8 island
(CD27- cells) and fewer in the NK island.

### umap_markers.png, marker_umaps_by_group/

Each marker’s intensity on the map.

![UMAP coloured by the intensity of nine markers, one panel per
marker](figures/hiv_umap_markers.png)

**Check:** colour scales differ between panels.

The folder holds one large map per marker (`umap_CD3.png`) and one per
category of the sample sheet (`umap_CD3_by_cohort.png`).
`--no-marker-group-umaps` skips it.

### umap_multigraph_overlay.png

Subclusters inside each population, and the marker curves of each.
Cropped here to the maps; the full image has a curve for every
subcluster and marker.

![Numbered subclusters inside each population on the UMAP, for all
samples and per group](figures/hiv_umap_multigraph_overlay.png)

### unsupervised_clusters.png

Clusters found without the population list (`--cluster`), beside the
gated populations.

![FlowSOM clusters on the UMAP beside the gated populations on the same
map](figures/hiv_unsupervised_clusters.png)

**Check:** a cluster of unlabelled cells is a population that the list
misses. A population much smaller than its cluster can be a misplaced
cut. **Here:** 12 clusters over 188,888 cells. Classical monocytes match
one cluster to 99.7%. Clusters 7 and 10 (6% of the cells) are mostly
unlabelled: the list has no definition for them. Naive and memory CD4 T
cells share cluster 1, because their one difference, CD45RA, has no gap.

## 5. Checks on the files

### acquisition_qc.png

Event rate during each measurement. Marked: slices that depart from the
rest of the file.

![Events per time slice for ten files with the unusual slices marked in
red](figures/hiv_acquisition_qc.png)

**Check:** gaps (clogs), spikes (bubbles) and steps. Nothing is removed;
the tables say what removing the slices would change. **Here:** every
tube ran low at the end. Leaving the marked slices out would change no
population by more than 1.5 percentage points.

### unmixing_qc.png

Spillover that is left after compensation or unmixing, per sample
against the other samples. Blue: more was subtracted than in the others.
Red: less.

![Heatmap of leftover spillover per sample and channel pair against the
cohort median, with unusual values marked](figures/hiv_unmixing_qc.png)

**Check:** a row with several marks is a sample whose compensation or
unmixing differs from the rest. This works on conventional and spectral
files. **Here:** ID8 is named. Its four pairs are markers that monocytes
carry together, so real co-expression is the other explanation, and the
verdict says so.

### spreading_receivers.csv

Channels that a bright neighbour makes wider. A gap can close this way,
and no gating method gets it back.

| Channel | Worst source | Widening | Samples without a gap |
|---------|--------------|----------|-----------------------|
| PD-1    | HLA-DR       | 1.4x     | 10 of 10              |
| CD123   | CD4          | 2.0x     | 9 of 10               |
| CD127   | CD4          | 2.5x     | 5 of 10               |
| CD11c   | CD16         | 3.3x     | 0 of 10               |

**Here:** PD-1 and CD123 are named as a problem of the panel, not of the
gating. CD11c spreads more but is bright enough to keep its gap.

### threshold_drift.png

Each sample’s cut per marker, by group.

![Cuts per marker and sample, split into controls and people with
HIV](figures/hiv_threshold_drift.png)

**Check:** a marker whose cuts differ between groups can create a
difference in frequency. **Here:** none of 17 markers is flagged.

## 6. Results

### group_comparison.png

Frequency per population and group, one point per donor.

![Bar charts with one point per donor for 14 populations in controls and
people with HIV](figures/hiv_group_comparison.png)

**Read with it:** `group_comparison_stats.csv` has the adjusted p value,
the effect size (Cliff’s delta) and the difference relative to the
uncertainty of the gates.

| Population | Control (median) | HIV (median) | Cliff’s delta | p | Adjusted p |
|----|----|----|----|----|----|
| Memory CD4 T cells | 20.7% | 14.8% | -0.84 | 0.032 | 0.44 |
| CD8 T cells | 14.3% | 26.3% | 0.68 | 0.095 | 0.44 |
| CD27- CD8 T cells | 2.1% | 12.5% | 0.68 | 0.095 | 0.44 |
| CD4:CD8 ratio | 2.46 | 1.14 | -0.68 | 0.095 | 0.095 |

**Here:** fewer CD4 and more CD8 T cells, the known pattern of chronic
HIV. None of it is significant after correction for 14 populations: with
five donors per group the smallest possible p is 0.008.

### group_differences.png

Effect size against p for every population.

![Cliff's delta against minus log10 p for 14 populations, with the
smallest p this design can reach as a
line](figures/hiv_group_differences.png)

**Check:** the blue line is the smallest p the group sizes allow.

### population_ratios.png

Ratios declared under `ratios:`.

![CD4 to CD8 ratio per donor in controls and people with
HIV](figures/hiv_population_ratios.png)

### functional_markers.png

Markers read inside a population, declared under `functional_blocks:`.

![Percent positive for activation and ageing markers on CD4 and CD8 T
cells in both groups](figures/hiv_functional_markers.png)

**Check:** no marker is read inside a population that it defines.
**Here:** fewer CD8 T cells carry CD127 in HIV (median 42% against 74%)
and more carry CD57 (52% against 32%), as expected for long-lasting
infection. No marker is significant after correction for ten tests.

`marker_state.png` draws every marker in every population, 169 panels
here, so it is not shown. Its table, `marker_state_stats.csv`, is easier
to search.

### sample_ordination.png

Samples placed by their populations and by their marker intensities.

![Two principal component plots of ten samples coloured by
group](figures/hiv_sample_ordination.png)

**Check:** a sample far from all others. This figure has no test.
**Here:** four of five controls lie close together; the people with HIV
differ more from one another.

## 7. Batches

Control cells measured in each of **18 batches** on a Cytek Aurora
([Zenodo 15388817](https://doi.org/10.5281/zenodo.15388817), CC BY 4.0).
Two unstimulated controls per batch serve as anchors: the correction is
learned from one (`anchor_set` A) and tested on the other (B). The
samples to correct are stimulated cells.

``` bash
--batch-column batch --correct-batch --batch-method anchor
```

Add these options to either command above. The sample sheet needs the
columns `batch`, `anchor` and `anchor_set`; see
[Advanced](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.md) for
the format.

### anchor_qc.csv

Distance between batches on the anchors that the correction never saw
(mean Earth Mover’s distance).

| Marker | Before | After | Change |
|--------|--------|-------|--------|
| CD3    | 0.52   | 0.32  | -38%   |
| CD4    | 0.76   | 0.48  | -36%   |
| CD8    | 0.57   | 0.40  | -29%   |
| CD19   | 0.44   | 0.26  | -40%   |
| CD25   | 0.30   | 0.17  | -43%   |
| CD56   | 0.59   | 0.38  | -36%   |

**Check:** the held-out set, not the set used for the fit, which always
looks nearly perfect (99% here). **Here:** batches are closer for all
six markers, and a part of the difference remains. In 12 of the 18
batches the two anchors look like tubes of the same cells, so this is
mostly a test on the same donor.

### batch_diagnostic.png

How well the batches mix on the UMAP, after the correction.

![UMAP coloured by 18 batches beside the distribution of the local
mixing score and its expected value](figures/batch_diagnostic_after.png)

**Check:** the solid line (observed) against the dashed line (what
chance gives). **Here:** 9.6 against 11.8, and 9.2 against 11.5 before.
The map improves little, and the verdict stays “substantial batch
structure”. The samples are stimulated and the anchors are not, which is
a [known
limit](https://bhagesh-h.github.io/cyRAVEN/articles/limitations.md) of
anchors.

## 8. Unmixing

Bone marrow organoids on a Cytek Aurora, with both the raw detector
files and the unmixed files ([Zenodo
22783306](https://zenodo.org/records/22783306), CC0; Barrachina and
others, 2026, *Stem Cell Reports*
[21(8):103014](https://doi.org/10.1016/j.stemcr.2026.103014)). Three
samples, 14 dyes, 48 detectors.

``` bash
--dir /data/unmixed/samples --raw-files /data/raw \
--single-stains /data/unmixed/reference_controls
```

### unmixing_residual.png

What each dye’s reference spectrum leaves unexplained, per detector.

![Leftover signal per detector for 14 dyes and autofluorescence, with
one line per sample](figures/unmixing_residual.png)

**Check:** a flat line fits. A shape that all samples share means that
the reference control does not match the stain in the samples. **Here:**
PerCP (10.1%), Alexa Fluor 700 (9.6%) and FITC (6.7%) fit worst. Four
dyes are too dim in these samples to judge, and the figure says so.

The run also reports that FITC, BV711, PE and Alexa Fluor 700 fall below
zero as autofluorescence rises: too much autofluorescence was probably
subtracted.

## Figures these datasets cannot produce

| Figure | Needs |
|----|----|
| `absolute_counts.png`, `absolute_counts_qc.png` | measured cells/uL (`count.<Population>` or `--absolute-counts`) |
| `clinical_*.png` | clinical columns in the sample sheet |
| `population_trajectories.png` | several visits per donor |
| `mass_*` tables | mass cytometry files (`--platform mass`) |
