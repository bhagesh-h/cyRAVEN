# About cyRAVEN

How cyRAVEN processes a data set, and the reasons for each method. Terms
are explained in
[Terms](https://bhagesh-h.github.io/cyRAVEN/articles/flow-cytometry.md).

## Why gate each sample separately

Manual gating varies between operators. When 38 operators gated the same
files, the median expanded uncertainty was 3.6%, and experience made no
significant difference (Grant and others, 2021, *PDA J Pharm Sci
Technol* 75:33). Across 320 clinical samples analysed by six
technologists on three harmonised cytometers, the spread followed the
operator more than the instrument (Mead and others, 2026, *Cytometry B*,
<doi:10.1002/cyto.b.70048>).

Copying one set of gate coordinates to every sample does not fix this.
Staining intensity varies with reagent lot, fluorochrome age, time to
acquisition and autofluorescence, so a fixed cut is too strict in dim
samples and too loose in bright ones. That error follows acquisition
order, which is often confounded with study group. cyRAVEN places each
cut inside its own sample and reports how precisely it is determined.

Per-sample cuts allow a population’s definition to differ between
groups; `threshold_drift_stats.csv` tests for that.

## The steps

![The pipeline stages in order, with explore mode as an optional
branch](images/pipeline-ten-stages.png)

| Step | Does | Function |
|----|----|----|
| 1 Read | match channels to markers, compensate | [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md), [`maybe_compensate()`](https://bhagesh-h.github.io/cyRAVEN/reference/maybe_compensate.md) |
| 2 Transform | arcsinh or logicle scale | [`derive_cofactor()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_cofactor.md) |
| 3 Gate | scatter, singlets, live, CD45+, then a cut per marker per sample | [`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md), [`resolve_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md) |
| 4 Score | count cells meeting each population rule | [`score_populations()`](https://bhagesh-h.github.io/cyRAVEN/reference/score_populations.md) |
| 5 Uncertainty | re-derive every cut on resampled events | [`threshold_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/threshold_uncertainty.md) |
| 6 Embed | UMAP with comparable cell numbers per sample | [`run_umap()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_umap.md) |
| 7 Test | compare groups, one value per sample | [`stats_group_comparison()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_group_comparison.md) |
| 8 Diagnose | check gates and populations | [`stats_threshold_drift()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_threshold_drift.md), [`cluster_gate_agreement()`](https://bhagesh-h.github.io/cyRAVEN/reference/cluster_gate_agreement.md) |
| 9 Explain | describe an unlisted cluster as a gating strategy | [`explain_cluster()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_cluster.md) |
| 10 Report | tables, figures, manifest, `report.html` | [`write_run_manifest()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_run_manifest.md) |

Each step is an exported function, so one can be run or replaced on its
own.

## 1 Read and compensate

Channels are named from `$PnS`, falling back to `$PnN`. The file’s
spillover matrix is applied where it has one. Without one, the data are
used as stored: spectral instruments write unmixed data with no matrix,
and a second correction would give wrong values. A matrix naming
detectors the data lack, where those detectors spill into present ones,
is refused rather than applied in part.

Compensation corrects the centre of a distribution, not its width. A
channel receiving spillover from a bright dye keeps a correctly centred
but wider negative population, two populations can merge, and the cut
then has no minimum to sit in. `spreading_receivers.csv` names the
channels where that happens. Another gating rule does not solve this.
With single-stain controls (`--single-stains`) the spillover spreading
matrix is computed as published (Nguyen and others, 2013).

## 2 Transform

Fluorescence spans four to five decades, so cuts are placed on a
transformed scale, and the transform decides where they land. On a
seven-colour T cell panel, lineage populations agreed within 0.1%
between transforms, while CCR7 and CD45RA memory subsets differed by
tens of percent: under arcsinh the CCR7 cut found a density minimum in
some samples and fell back in others; under logicle it found one in
every sample.

**Arcsinh** (default). The cofactor sets the width of the linear region
near zero. It is found by bisection until the interquartile range of the
background reaches a target, about 1.6 standard deviations of a negative
population, so a symmetric negative stays one peak. This is a heuristic,
not a published criterion. It is pooled across samples so one weak file
does not set the scale, and estimated on scatter-gated single cells so
debris does not. The value of 5 common in mass cytometry over-expands
the background of fluorescence data.

**Per-marker cofactors** (`--per-marker-cofactor`) are the published
recommendation for flow data (den Braanker and others, 2021; Azad and
others, 2016) but are not the default. On a whole-blood cohort scored
against manual gating they ranked samples no better (mean Spearman 0.64
for both) with larger worst-sample errors; on a PBMC cohort they emptied
CD4 T cells in 3 of 30 samples.

**Logicle** (`--transform logicle`). Width *w* = (*m* -
log₁₀(*t*/\|*r*\|))/2, with *r* the 5th percentile of the negatives and
*t* the channel’s declared range (`$PnR`), fitted per channel (Parks and
others, 2006) and pooled across the panel. Fitting per file would put
each sample on its own scale.

On a conventional whole-blood cohort against manual gating, logicle, the
derived arcsinh cofactor and a fixed cofactor of 150 gave the same
median error (0.48 percentage points).

## 3 Gate

**Hierarchy.** Four gates come before any marker, each derived in the
sample:

1.  **Scatter.** The lower FSC-A bound sits at the lowest qualifying
    density minimum, not the deepest: in whole blood the deepest can lie
    between two groups of cells and cut out the granulocytes.
2.  **Singlets.** Doublets have a low FSC-H:FSC-A ratio. Events are kept
    above median − *k*·MAD of the ratio (`--singlet-mad-k`, 3).
    One-sided, since a high ratio is not a doublet.
3.  **Live cells.** Dead cells take up amine-reactive and DNA dyes. The
    cut sits at the minimum above the live peak, or a tail gate where
    there is none. `--viability-dead-side lower` reverses it for
    live-cell dyes.
4.  **CD45+.** The parent of every population, so every frequency is a
    percent of CD45+ cells.

A sample whose CD45+ share is under 5% of live cells fails staining QC
(`staining_qc.csv`) and is left out of the tests.

**Cuts.** Each marker is cut on the sample’s own CD45+ cells, in this
order:

| Rule | When | `source` |
|----|----|----|
| Density minimum between the negative and positive peaks | there is one | `valley` |
| The declared unstained or FMO control’s 99.5th percentile | no minimum, and a control applies | `control_q995`, `fmo_q995` |
| Tail gate: 3.5 robust SD above the main peak | no minimum | `tailgate` |
| Fixed percentile | no tail gate either | `quantile_fallback` |

The tail gate’s spread is the smaller of the MAD of the mirrored half
below the peak and the peak’s half-width at half maximum on the cut
side, so a positive shoulder or a second negative hump does not widen
it. openCyto’s `gate_tail` (Finak and others, 2014) treats the same case
by where the slope flattens; the two agree on a normal negative. The
rule assumes the main peak is the negative cells. For a marker most
cells carry, declare `tail: lower`, a fixed cut, or a `parent:` in which
it separates.

A tail gate or fallback is flagged for review: it carries no evidence
that the marker separated positive from negative cells.

**Adaptive gates** (`--adaptive-gates`) try a ladder of smoothing
widths, the tail rule and Otsu’s split, and keep the cut in the deepest
gap. On a spectral PBMC cohort the fixed smoothing left 65% of cuts on
the fallback percentile: the histogram was under-smoothed (the viability
dye showed 32 peaks in one sample). The ladder brought fallbacks under
1%.

**Peer cuts** (`--peer-cuts`). Where a marker has a minimum in most
samples of a panel but not in this one, the sample takes their median.
Each change is a row of `gate_adjustments.csv`. A replaced cut changes
the cells of every population it gates, so the cuts, pairs and contours
within those populations are found again on the new parent before the
sample is scored. Every cut is also compared with its panel’s median
(`peer_median`, `robust_z`, `scale_outlier` in `thresholds_used.csv`);
that check cannot see a cohort that moved as a whole, which
`--write-baseline` and `--baseline` compare across runs.

**Controls must be declared.** A control sets the cut for markers with
no minimum. A stained sample used that way puts the cut at the top of a
real distribution: on twelve patient samples with no declared control, a
failed sample promoted to reference put T cells at 0.034% of CD45+, over
a hundred times too low. Only rows with `is_control = TRUE` are used as
controls.

**Do not repeat CD45.** A population that requires `CD45: above` gets a
second CD45 cut inside the CD45+ cells: in whole blood that removes the
CD45-dim granulocytes, in PBMC it keeps almost nothing above the tail
gate. Removing the repeated requirement once took classified cells from
21% to 88% on one cohort.

## 4 Score

A cell belongs to a population when it meets every condition against its
sample’s cuts. For the single label per cell, a cell meeting a
population and its subset takes the subset. A cell meeting two
definitions, neither inside the other, takes the one with more
conditions only when both are subsets of one declared lineage (classical
and HLA-DR-low monocytes, both inside Monocytes). Otherwise two lineages
claim the cell, the number of conditions says nothing about which is
right, and it is labelled “Several definitions”
(`definition_overlaps.csv` counts both kinds). Labelling it by its
nearest unambiguous neighbours was tried and agreed with corrected
definitions on only a third of such cells: those cells sit where both
definitions’ clear cases are excluded. Cells meeting no definition are
`Other CD45+`. `parent:` cuts a population’s markers on its parent’s
cells, as a gating template does (Finak and others, 2014): a cut across
all leukocytes sits wherever the dominant lineages put a valley, which
is not where CD25 separates inside CD4 T cells (Santegoets and others,
2015).

Positivity of a measured marker (`functional_blocks:`,
`population_marker_mfi.csv`) is read against a cut derived inside each
population, for the same reason.

A lineage marker with almost no cells above the panel’s reference cut in
one sample, while the others have many, may have failed in that sample.
It is flagged (`lineage_staining.csv`, `suspect_failed_stain`) and its
cut marked for review, but its populations are still reported: a failed
stain and a sample with almost none of those cells look the same, and
the decision to exclude is the user’s. Seen on a validation cohort: five
samples with T cells at 0.007-0.26% of CD45+ cells where the rest had
7-59%.

## 5 Uncertainty and detection limits

A cut’s `source` says which rule placed it, but not how reliable it is.
Each cut is re-derived on bootstrap resamples of its events (counting)
and across the settings that placed it (method); the two combine in
quadrature (`threshold_uncertainty.csv`). Larger parents are resampled
m-out-of-n and rescaled: by (m/n)^(1/3) for valley and tail cuts, whose
location converges at the cube-root rate, by (m/n)^(1/2) for quantile
cuts. `bootstrap_valley_rate` is the share of resamples that found the
minimum again: near 1 is a real boundary, near 0.5 is noise.

The spread is carried to every population that reads the marker, plus
the CD45 term, which fixes every denominator (`uncertainty_budget.csv`).
Counting error is the Wilson half-width (`u_counting_pct_points`); the
binomial standard error is zero when no events are seen. `lod_pct` and
`loq_pct` are 20 and 50 events as a percent of the sample’s parent. None
of this changes a reported cut.

## 6 Embed

Scatter, viability, time and height/width duplicates are left out of the
UMAP. Every sample contributes up to the lower-quartile cell count, so
acquisition depth does not shape the map. `--subsample rare` weights
cells by inverse density so a population too small to form a cluster can
appear.

## 7 Test

**One value per sample.** Cells of one sample are not independent
observations, and their number depends on how long the sample was
measured. Each sample is therefore reduced to one value before testing.
Two groups are compared with an exact Wilcoxon rank-sum test (ties
included), more than two with Kruskal-Wallis (by permutation when the
chi-squared would be conservative), with Cliff’s delta and
Benjamini-Hochberg. Samples from one donor are not independent; pairing
is never guessed, because two donors sharing a label look the same as
one donor sampled twice, so `--paired-column` and `--condition-column`
declare it.

Frequencies are shares: one population can rise because another fell.
`compositional_clr_stats.csv` re-tests on centred log-ratios, and
absolute counts show a change in size.

A covariate is a confounder only when it differs between groups and is
associated with the outcome within them (`confounding_diagnostics.csv`).
Clinical variables such as severity scores are not treated as
confounders: `--clinical-columns` tests their association with every
population.

**Batch correction is refused when batch and group overlap.** Above
Cohen’s limit for a large association, Cramér’s *V* = 0.5/√(k − 1), a
correction would also remove differences between the groups. Correction
applies to the embedding and clustering only; per-sample cuts are
batch-local already.

## 8 Diagnose

| Output | Answers |
|----|----|
| `threshold_drift_stats.csv` | do cuts differ between groups, making a difference partly definitional |
| `population_marker_heatmap.png` | does each population express what its definition requires |
| `cluster_gate_agreement_*.csv` | does a cluster hold cells no population names, or a population span several clusters |
| `gate_transferability.csv` | does a learned gate hold on a donor it was not fitted to |
| `batch_mixing_stats.csv`, `batch_group_confounding.csv` | batch structure in the map, and its overlap with group |
| `fmo_agreement.csv` | does the derived cut agree with the FMO, in units of its own uncertainty |

## 9 Explain

[`explain_cluster()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_cluster.md)
turns a cluster into a gating strategy: the two most discriminating
markers, a convex polygon in that plane, then the same on the cells
inside it. A polygon rather than two cuts, because a pair of cuts is a
rectangle and an oblique boundary forced into one admits contaminants or
loses cells. Metrics are on held-out events. It never changes a scored
population.

## 10 Report

`run_manifest.txt` records R and package versions, git commit, the full
command, and every input file with size and modification time. It is
written before the slow steps and again at the end, so an interrupted
run says `status: failed`. A failed run still writes `report.html` with
the error and everything produced before it.

## Explore mode

|  | Declared (default) | Explore (`--explore`) |
|----|----|----|
| Input | population rules | the FCS files |
| Output | named populations with uncertainty | numbered clusters over every usable channel |
| Finds | what you listed | populations nobody listed |
| Cells | CD45+ | single cells, after its own debris and dead-cell screen |

The declared analysis reports only the populations in the config, and a
population can contain two cell types that change in opposite
directions. Clustering finds such cell types, but its clusters have to
be named afterwards, and the number of significant clusters depends on
the settings: one cyCONDOR run went from 1 significant cluster to 8 when
only the number of sampled cells was changed.

The two analyses exchange this information:

| From → to | What | When |
|----|----|----|
| declared → explore | transform and cofactor; group labels | always |
| declared → explore | per-sample cuts, so clusters are named (`CD19+ HLA-DR+ CD3-`) from each cell’s own sample cut; staining QC verdict as a column; batch-group verdict | `--maybe-learn` |
| explore → declared | populations spanning several clusters, clusters nothing covers (`spec_gaps.csv`) | `--maybe-learn` |
| either way | the parent gate, the definitions, any change to a declared frequency | never |

Explore mode does not change any result of the declared analysis.

`explore_suggested_spec.yaml` is never adopted automatically.
Definitions read off the same cells would make the concordance checks
circular, and declaring the clusters that differed between groups
selects on the outcome.

| Use | Verdict |
|----|----|
| explore cohort A, curate, declared run on cohort B | clean |
| explore, curate, declared run on the same cohort | acceptable; say the definitions came from the data |
| read explore’s group tests, declare the clusters that differed | invalid |

Explore clusters every channel, scatter and viability included, so its
QC can find debris, dead cells and granulocytes; it judges whole SOM
nodes rather than events; it ignores a QC gate that keeps under 5% of
cells; and it equalises cells per sample after the gate so faceted
panels compare like with like. Its tests are the same donor-level
function as the declared path, and every result row carries the
batch-group verdict.

## Compared with other tools

| Capability | cyRAVEN | Also in |
|----|:--:|----|
| Per-sample gate derivation | yes | none of FlowSOM, Phenograph, cyCONDOR, diffcyt, CATALYST |
| Uncertainty carried to every frequency | yes | none |
| Detection limits per population | yes | none |
| Group tests on one value per sample | yes | diffcyt; possible in cyCONDOR and CATALYST |
| Refuses batch correction when confounded | yes | none |
| Unsupervised discovery | yes | all |
| Clusters named from per-sample cuts | yes | none |
| Cluster turned into gate geometry, Gating-ML 2.0 export | yes | none |
| Empirical-Bayes moderation across clusters | `--edger`, `--state-test limma` (beside the rank tests) | diffcyt |
| Trajectory inference | no | cyCONDOR |
| Cluster count found from the data | no | Phenograph, cyCONDOR |

What is left out, and why, is in
[Limitations](https://bhagesh-h.github.io/cyRAVEN/articles/limitations.md).
