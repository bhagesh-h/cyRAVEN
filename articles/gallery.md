# Gallery

Every figure a run writes, unmodified, with what to check and what the
demo run shows.

## The data and the command

The GvHD dataset shipped with flowCore (Brinkman and others, 2007, *Biol
Blood Marrow Transplant* 13:691): 35 samples from 5 transplant
recipients at up to 7 visits, panel CD15, CD45, CD14, CD33 with scatter
and Time, 2,205 to 66,105 events per file. GvHD grade 1 (7 samples)
against grade 3 (28); there is no healthy arm, and grade is confounded
with donor. The files record pulse height only, so the singlet gate is
skipped. Eight samples fail staining QC.

`--demo` writes the files with `$PnS` shortened to the marker
(`CD15 FITC` → `CD15`) and the single area channel `FL2-A` dropped.

``` bash
docker run --rm -v "$PWD:/w" cyraven:1.0.0 --demo /w/demo
docker run --rm \
  -v "$PWD/demo:/data:ro" -v "$PWD/results:/results" \
  cyraven:1.0.0 \
  --dir /data/fcs --samples /data/samples.csv --config /data/panel.yaml \
  --group-column cohort --reference-group "GvHD grade 1" \
  --batch-column visit --cluster \
  --outdir /results
```

The image pins R 4.4.3, a dated CRAN snapshot and Bioconductor 3.20, and
the run is seeded (42), so the figures reproduce. Groups are coloured
green (reference), red, purple, amber, blue, pink, the same in every
figure.

## 1. Gates

### recon_diagnostics.png

Scatter gate per sample.

![Forward-scatter density per sample with the derived scatter gate
boundary marked](figures/demo_recon_diagnostics.png)

**Check:** the boundary sits in the trough between debris and cells.
**Demo:** no FSC-A minimum (`using the 60th percentile` in the log), so
the lower edge is a percentile.

### gating_qc.png

Every cut on the density it came from; red cuts need review.

![Per-sample marker densities with each derived threshold drawn on the
distribution it came from](figures/demo_gating_qc.png)

**Check:** cuts in troughs, not on the side of a single peak. **Demo:**
103 of 175 cuts found a minimum, 72 fell back; see spreading below.

## 2. Precision and counts

### frequency_uncertainty.png

Each sample’s frequency with the uncertainty from its cuts.

![Population frequency per sample with gate placement uncertainty as an
interval](figures/demo_frequency_uncertainty.png)

**Check:** bars narrower than the spread between samples. **Demo:** true
for all five populations.

### uncertainty_budget.png

Which cut each population’s uncertainty comes from.

![Stacked contribution of each marker threshold to every population's
uncertainty](figures/demo_uncertainty_budget.png)

**Check:** a population dominated by one marker: that cut is the one to
inspect.

### detection_limits.png

Samples per population above the limits of detection and quantification.

![Populations counted by whether their event count clears the limits of
detection and quantification](figures/demo_detection_limits.png)

**Check:** populations mostly below the limit of quantification cannot
be fixed by gating. **Demo:** of 135 values, 104 quantified, 5 detected
only, 26 below detection, mostly small populations in the smallest
files.

## 3. Populations

### population_marker_heatmap.png

Marker intensity per population, z-scored; required markers outlined.

![Heatmap of z-scored marker intensity across the declared
populations](figures/demo_population_marker_heatmap.png)

**Check:** each population shows the markers its definition requires.

### population_mfi_heatmap.png

Median intensity in instrument units (median over samples of each
sample’s median); colour scaled per marker; bar = share of CD45+.

![Heatmap of median fluorescence intensity per population and marker,
with the value printed in each tile and a bar of each population's
share](figures/demo_population_mfi_heatmap.png)

**Check:** compare values between runs only at the same instrument
settings. **Demo:** lymphocytes CD45 696, CD14/CD33/CD15 ≤ 3;
granulocytes highest SSC (315 vs 81). CD45 reads 1.0k for every myeloid
population because more than half their events sit at the top of the
files’ 0-1,023 range.

### population_mfi_dotplot.png

Size = percent positive, colour = scaled median.

![Dot plot of percent positive as dot size and scaled median intensity
as colour, per population and
marker](figures/demo_population_mfi_dotplot.png)

**Check:** a large pale dot is uniformly dim; a small dark dot is a
bright minority. **Demo:** monocytes 100% CD14+, 0% CD15+; CD33-positive
myeloid cells about 50% CD14+ (half are monocytes, which its definition
allows).

### population_frequencies.png

Pooled composition across samples.

![Pooled population composition across all
samples](figures/demo_population_frequencies.png)

### cohort_composition_heatmap.png

Each group’s share of every population, after equalising group sizes.

![Heatmap of each group's share of every population after normalising to
a common cell count](figures/demo_cohort_composition_heatmap.png)

**Check:** an even split is 50%.

## 4. Embedding

### umap_composition.png

UMAP by population, with each population’s definition, share of embedded
cells and share per group, and percent positive per marker. One label
per cell, so shares sum to 100 (unlike `population_frequencies.csv`).

![Shared UMAP coloured by population beside a legend of each
population's defining markers, share of embedded cells and share per
GvHD grade](figures/demo_umap_composition.png)

**Demo:** 83% of embedded cells are `Other CD45+` (five populations on a
four-colour panel). Lymphocytes are 24.9% of grade 1 cells and 3.9% of
grade 3, but only 5 of 22 samples hold any: read `pct_median_per_sample`
and the per-donor test before the pooled share.

### umap_overview.png

![Shared UMAP embedding coloured by population, sample and
group](figures/demo_umap_overview.png)

**Demo:** fewer than two lineage markers, so all four markers are used.

### umap_overview_by_group.png

![Shared UMAP embedding split into one panel per GvHD
grade](figures/demo_umap_overview_by_group.png)

### umap_markers.png

![Shared UMAP embedding coloured by each marker's intensity in
turn](figures/demo_umap_markers.png)

### marker_umaps_by_group/

One full-size UMAP per marker (`umap_CD3.png`, all samples) and one per
category in the sheet (`umap_CD3_by_<category>.png`), for every
category, not only `--group-column`. Colour scale shared within a file,
clipped to the 1st-99th percentile. Numeric, identifier and single-level
columns are not split; past four categories the rest are named in the
log. `--no-marker-group-umaps` skips the folder.

### umap_density.png, umap_density_by_group.png

![Cell density across the shared UMAP
embedding](figures/demo_umap_density.png)

![Cell density across the shared UMAP embedding, split by GvHD
grade](figures/demo_umap_density_by_group.png)

### umap_multigraph_overlay.png

Subclusters within each population on the shared map.

![Subclusters within each declared population drawn on the shared
embedding](figures/demo_umap_multigraph_overlay.png)

### unsupervised_clusters.png

FlowSOM clusters (`--cluster`), made without the population list.

![Self-organising map metaclusters on the shared embedding, with their
declared-label composition](figures/demo_unsupervised_clusters.png)

**Check:** a cluster of unlabelled cells (missing population); a
population much smaller than the cluster it dominates (misplaced cut).
**Demo:** 12 clusters over 22,702 cells, none undescribed. Lymphocytes
and Myeloid marker negative share cluster 1 (36.9% and 35.8% of its
11,724 cells): the two definitions select largely the same cells.
Granulocytes, CD33 positive myeloid and Monocytes span 6.13, 5.91 and
3.39 effective clusters.

## 5. Why a cut did not resolve

### acquisition_qc.png

Event rate over each acquisition; flagged intervals marked.

![Event rate across each acquisition with the flagged intervals
marked](figures/demo_acquisition_qc.png)

**Check:** troughs (clogs), spikes (bubbles), steps (settings changes).
**Demo:** 14 of 35 stable, 11 minor, 10 unstable. Removing the flagged
intervals would move the largest population by 5.749 points, an order of
magnitude more than its gate uncertainty.

### Spillover spreading (tables)

| Receiver | Worst source | Widening | Fallback rate |
|----------|--------------|----------|---------------|
| CD15     | CD33         | 3.06x    | 0.40          |
| CD45     | CD15         | 1.51x    | 0.40          |
| SSC-A    | CD15         | 1.38x    | 0.26          |
| CD14     | CD45         | 1.10x    | 0.57          |
| CD33     | CD14         | 0.99x    | 0.43          |

CD15’s fallbacks follow from spreading by CD33; CD14 has the most
fallbacks with almost no spreading, so its cause is something else.

## 6. Results

### group_comparison.png

Abundance per population between groups, one point per sample.

![Per-population abundance between GvHD grades as per-sample
distributions](figures/demo_group_comparison.png)

**Read:** adjusted p, Cliff’s delta, `difference_over_gate_u`,
`difference_over_total_u`. **Demo:** none of five populations reaches p
\< 0.05. Myeloid marker negative: delta -0.254, p = 0.37,
`difference_over_gate_u` 11.29: far larger than the gate’s movement, and
still not significant across five donors.

### marker_state.png

![Percent positive per population and marker, compared between GvHD
grades](figures/demo_marker_state.png)

**Demo:** 50 tests, none at p \< 0.05.

### functional_markers.png

Markers measured inside populations (`functional_blocks:`).

![Marker intensity within scoped populations, compared between GvHD
grades](figures/demo_functional_markers.png)

**Check:** no marker is read inside a population it defines. **Demo:**
CD33 on granulocytes delta -0.333, p = 0.24; CD14 and CD15 in CD33+
cells delta 0.000, p = 1.0, with values spread widely and the groups
interleaved.

### population_ratios.png

![Declared population ratios compared between GvHD
grades](figures/demo_population_ratios.png)

**Demo:** granulocyte to lymphocyte, delta 0.271, p = 0.39.

## 7. Confounding

### threshold_drift.png

![Per-sample thresholds per marker, checked for separation by study
group](figures/demo_threshold_drift.png)

**Demo:** five markers, none flagged.

### batch_diagnostic.png

![Batch mixing in the shared embedding against a permutation
null](figures/demo_batch_diagnostic.png)

**Demo:** iLISI 3.982 against a null of 5.625, p = 0.048: cells cluster
by visit. All four markers differ between visits by at least 1.1 MAD
(worst CD14, 1.24, visit 4 against 7). Cramér’s *V* between visit and
grade is 0.26, so correction would be allowed.

## Figures this cohort cannot produce

| Figure | Needs |
|----|----|
| `absolute_counts.png`, `absolute_counts_qc.png` | measured cells/uL (`count.<Population>` or `--absolute-counts`) |
| `clinical_*.png`, `population_trajectories.png` | clinical columns, paired design |

Their designs follow published conventions: the cytometry volcano plot
with Cliff’s delta on x (`group_differences.png`), effects with
intervals per REMARK (`clinical_effects_<variable>.png`), the
correlogram (`clinical_variables_correlation.png`), the annotated
immunoprofiling matrix (`clinical_landscape.png`) and per-patient
trajectories split by outcome (`population_trajectories.png`).
`group_differences.png` also draws the smallest p the design can reach.

The demo shows the diagnostics on difficult data; it does not show that
cyRAVEN detects a real biological effect.
