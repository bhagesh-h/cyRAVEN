# About cyRAVEN

How cyRAVEN processes a data set, and the reasons for each method.

## Why gate each sample separately

Manual gating varies between operators. When 38 operators gated the same
files, the median expanded uncertainty was 3.6%, and experience made no
significant difference (Grant and others, 2021, *PDA J Pharm Sci
Technol* 75:33). Across 320 clinical samples analysed by six
technologists on three harmonised cytometers, the spread followed the
operator more than the instrument (Mead and others, 2026, *Cytometry B*,
[doi:10.1002/cyto.b.70048](https://doi.org/10.1002/cyto.b.70048)).

Copying one set of gate coordinates to every sample does not fix this.
Staining intensity varies with reagent lot, fluorochrome age, time to
acquisition and autofluorescence, so a fixed cut is too strict in dim
samples and too loose in bright ones. That error follows acquisition
order, which is often confounded with study group. cyRAVEN places each
cut inside its own sample and reports how precisely it is determined.

Per-sample cuts allow a population’s definition to differ between
groups; `threshold_drift_stats.csv` tests for that.

## The steps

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

`--compute-spillover` computes the spillover matrix from the same
controls
([`compute_spillover()`](https://bhagesh-h.github.io/cyRAVEN/reference/compute_spillover.md)).
In a single stain, another detector receives a fixed share of the dye’s
signal. That share is the slope of a robust linear regression on the
main scatter population, as in AutoSpill (Roca and others, 2021).
AutoSpill’s later refinement is left out: on four public sets it did not
lower the error on events held out. Two further estimates, a regression
on all events and the difference of medians, must agree with it within
0.05. On 127 public controls with a known matrix, 78 agreed and were at
most 0.031 off; among the rest were errors of up to 0.49. Agreement does
not show a control that is too dim, because noise on the dye’s own
detector lowers every estimate by the same share, so that share may be
at most 5%.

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
    between two groups of cells and cut out the granulocytes. Without a
    minimum the bound would be the 60th percentile. Either cut is
    applied only where the events below it are debris. With CD45 in the
    panel, debris is CD45-negative; without it, debris carries none of
    the lineage markers the config gates on, so the stained share below
    the cut must be under 0.8 times the share above. Where the events
    below are cells, no cut is made and only the outer 0.1% is trimmed
    (`skipped_no_debris` in `scatter_core.csv`, which gives the test’s
    numbers for every file). On pre-gated files the 60th percentile had
    removed 60% of the cells.
2.  **Singlets.** Doublets have a low FSC-H:FSC-A ratio. Events are kept
    above median − *k*·MAD of the ratio (`--singlet-mad-k`, 3).
    One-sided, since a high ratio is not a doublet.
3.  **Live cells.** Dead cells take up amine-reactive and DNA dyes
    (Perfetto and others, 2006). The cut sits at the first minimum above
    the live peak, not the deepest: a dye can show live, damaged and
    dead cells, and the deepest minimum often lies between the damaged
    and the dead, which calls the damaged cells live. Without a minimum
    the cut is a tail gate above the live peak. A declared viability FMO
    (`fmo_for:` the dye) sets the reference instead. A cut above every
    event is reported as “no dead population found”.
    `--viability-dead-side lower` reverses the rule for live-cell dyes.
4.  **CD45+.** The parent of every population, so every frequency is a
    percent of CD45+ cells. Where the cut lies above the main peak of
    the live cells, it sits inside the leukocytes (thymocytes are dimmer
    than mature T cells), so the minimum below that peak is used
    (`valley_below_mode`). A panel without CD45 makes every live cell
    the parent; the log says so, and `parent_is_all_live` in
    `population_frequencies.csv` marks it.

A sample whose CD45+ share is under 5% of live cells fails staining QC
(`staining_qc.csv`) and is left out of the tests. `staining_qc.csv` also
flags a live share more than 15 points from the median of the samples of
the same panel and tissue (`live_share_outlier`): a live cut in the
wrong place moved one well of an open ICS set from 68% to 91% live.

**At reading.** Events at the top of a fluorescence channel’s range are
removed. Events saturated only in scatter are kept, since their
fluorescence is on scale: they are large or granular cells, and removing
them had taken 85% of the alveolar macrophages of a mouse lung. Where 20
or more events are removed, `margin_composition.csv` compares their
markers with the kept events and the log warns when a marker is positive
more than twice as often among them.

**Cuts.** Each marker is cut on the sample’s own CD45+ cells, in this
order:

| Rule | When | `source` |
|----|----|----|
| Density minimum between the negative and positive peaks | there is one | `valley` |
| Density minimum below a weak bright population | no minimum among peaks above 2% of the tallest, but one among peaks down to 0.5%, with at least 0.2% of events above it reaching 1.5 units beyond | `valley_low_peak` |
| The declared unstained or FMO control’s 99.5th percentile | no minimum, and a control applies | `control_q995`, `fmo_q995` |
| 10 ion counts (mass cytometry) | no minimum, and most events are above 10 counts | `count_background` |
| Tail gate: 3.5 robust SD above the main peak | no minimum | `tailgate` |
| Fixed percentile | no tail gate either | `quantile_fallback` |

The weak bright population is the megakaryocyte case: on an open
bone-marrow set CD41 had a flat bright population at 0.5% of the
negative peak’s height, and the tail gate in the negatives’ shoulder
gave 10 to 30 times the authors’ counts. For a lineage marker such a cut
is kept only where the events above it hold fewer cells the config
excludes than above the tail gate (a CD16 mode made of neutrophils is
not NK cells).

An FMO’s cut is its 99.5th percentile. Its right tail is mostly
spreading from the other dyes, which an FMO exists to measure (Roederer,
2001), so the tail is trimmed only where the FMO’s density has a minimum
below that percentile, a separate population. A density minimum below
the control’s cut is replaced by the control (`_valley_rejected`).

Ion counts have a true zero (Bandura and others, 2009): a cell without
the metal tag reads a few counts at most. So on `--platform mass` a
marker with no minimum and most events above 10 counts is cut at 10
counts, since the tail gate would go above the positive cells. Where the
negatives themselves reach past 10 counts, a no-minimum cut is raised to
the 99.5th percentile of the marker on cells the config excludes from
every population positive for it (`negative_reference`). The raise is
kept only where it takes more negatives than positives out of the
positive population, judged from those cells’ share on each side.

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

**Cuts within a parent.** A population with `parent:` has its markers
cut on the parent’s events by the same rules. A parent of a few hundred
cells often shows no minimum where all CD45+ cells do; then the CD45+
minimum is used (`cd45_valley_fallback`). A within-parent tail gate that
leaves more than 99% of the parent on one side removes nothing (CD127
within CD4 T cells: 99.2% below, and Tregs came out at 31% of CD4 T
cells), so the CD45+ cut is used instead (`cd45_cut_fallback`). Both are
flagged when the replacement also leaves the parent on one side.

**Unstimulated wells (ICS).** A cytokine in mostly unresponsive cells
has no minimum, and its tail gate is a convention: on an open ICS set it
sat at 2.2 where the manual CD107a gate started at 3.9. ICS reports the
response after subtracting the unstimulated well of the same donor, and
most such backgrounds are 0.1% or lower (Maecker and others, 2005). A
`background_sample` column in the sample sheet names each stimulated
well’s unstimulated well. Every functional marker cut within a parent is
then set at the 99.9th percentile of the same parent in that well (at
least 1,000 events; `background_q999`), so at most 0.1% of the
unstimulated cells are positive. On the same set this gave 3.93.
`pct_background` and `pct_minus_background` are added to
`population_frequencies.csv`.

**Adaptive gates** (`--adaptive-gates`) try a ladder of smoothing
widths, the tail rule and Otsu’s split, and keep the cut in the deepest
gap. On a spectral PBMC cohort the fixed smoothing left 65% of cuts on
the fallback percentile: the histogram was under-smoothed (the viability
dye showed 32 peaks in one sample). The ladder brought fallbacks under
1%.

**Peer cuts** (`--peer-cuts`). Where a marker has a minimum in most
samples of a panel but not in this one, the sample takes their median; a
tail gate far from the others’ cuts (robust z above 3.5) does too.
Within a parent the peers’ minima within the same parent are used. Peers
are the samples of the same tissue (`--tissue-column`, by default a
column named `tissue`), across groups and conditions: autofluorescence
differs between tissues, lung most of all (Chang and others, 2023;
Baumann and others, 2024), while samples compared with each other need
the same cut, or the cut absorbs the difference being tested (Finak and
others, 2014). Where the samples of a tissue cannot set the cut (fewer
than three other cuts, or within a parent fewer than three minima), all
samples of the panel are the peers, and the reason in
`gate_adjustments.csv` says so: with one thymus among six tissues, its
CD4 tail gate counted 1.3% of CD45+ cells as CD4+ CD8+ thymocytes, and
the other tissues’ cut 85.7%. Each change is a row of
`gate_adjustments.csv`. A replaced cut changes the cells of every
population it gates, so the cuts, pairs and contours within those
populations are found again on the new parent before the sample is
scored.

**Checks on the cuts.** Every cut is compared with the same cut in the
other samples of its panel (`peer_median`, `robust_z`, `scale_outlier`
in `thresholds_used.csv`). At least four other samples are needed: with
two donors measured twice, the others’ median is the other donor’s cut.
Where a marker’s cuts fall into two groups (a gap of at least 1 between
them, two or more samples on each side), the log names both groups,
since no single sample is the outlier then. Each warning names the
populations that use the cut, and the same checks are made on the cuts
within parents. They compare all samples of the panel, whatever their
tissue, so where several tissues are run together a difference between
tissues shows as two groups or as outliers: in six mouse tissues, the
spleen’s F4/80 cut, at a density minimum (2.34), is flagged against the
other tissues’ median (0.98), and so are the FMO tubes stained from
spleen. These checks cannot see a cohort that moved as a whole, which
`--write-baseline` and `--baseline` compare across runs. A cofactor that
stopped at the edge of its search range is named in the log.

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
the decision to exclude is the user’s.

A marker with fewer than 20 events above its cut (`--lod-events`) in
every sample is named in the log, because the populations that need it
are then empty. On an open CyTOF PBMC set CD3 was 0% positive in all
eight samples, and every T-cell population was empty.

Events above the cuts of two lineages the config keeps apart (one
population needs A and not B, another B and not A, and no population
needs one of them and allows the other) are counted in
`lineage_conflicts.csv`, with the share saturated in scatter. Only pairs
of cuts at a density minimum or from a control are judged; the log warns
above 2% of CD45+. They are conjugates, missed doublets or
autofluorescent cells, and they enter several definitions at once.
Nothing is removed.

Beside each value, `population_frequencies.csv` says what the number
rests on:

| Column | Says |
|----|----|
| `cuts_without_minimum` | the cuts in the definition, inherited ones included, that no density minimum placed |
| `cut_above_positive_peak` | cuts without a minimum above a main peak more than 3.5 SDs from zero signal: most cells may carry the marker and be counted as negative |
| `cut_unstable` | cuts found again in fewer than 80% of resamples |
| `cut_on_spread_receiver` | tail-gate cuts on a channel that receives spreading, where an “above” frequency is an upper bound |
| `overlaps_with` | other lineages’ definitions that also match the population’s events, with the share |
| `parent_is_all_live` | the CD45 gate was skipped, so the percentage is of live cells |

The log names the populations for which these hold in most samples,
counting study samples only, not controls. A population sharing more
than a third of its events with another lineage is not a count of one
cell type.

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
Benjamini-Hochberg. Samples from one donor are not independent ([Lazic
2010](https://doi.org/10.1186/1471-2202-11-5)). Where a `patient_id` has
several samples in one group, their median is tested, so each donor
counts once; `n_samples_reference` and `n_samples_comparison` give the
samples behind the values. A donor sampled in two groups needs a paired
test, which `--paired-column` and `--condition-column` declare.

`no_minimum_reference` and `no_minimum_comparison` count the samples of
each group whose cut had no density minimum. If only one group has them,
the difference can come from where the cut was placed.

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
| Per-sample gate derivation | yes | openCyto, flowDensity; none of FlowSOM, Phenograph, cyCONDOR, diffcyt, CATALYST |
| Uncertainty carried to every frequency | yes | none |
| Detection limits per population | yes | none |
| Group tests on one value per sample | yes | diffcyt; possible in cyCONDOR and CATALYST |
| Refuses batch correction when confounded | yes | none |
| Unsupervised discovery | yes | all |
| Clusters named from per-sample cuts | yes | none |
| Cluster turned into gate geometry, Gating-ML 2.0 export | yes | hypergate and GateFinder find gates for a cluster; CytoML writes Gating-ML |
| Empirical-Bayes moderation across clusters | `--edger`, `--state-test limma` (beside the rank tests) | diffcyt |
| Trajectory inference | no | cyCONDOR |
| Cluster count found from the data | no | Phenograph, cyCONDOR |

What is left out, and why, is in
[Limitations](https://bhagesh-h.github.io/cyRAVEN/articles/limitations.md).

## References

- Azad A, Rajwa B, Pothen A (2016). flowVS: channel-specific variance
  stabilization in flow cytometry. *BMC Bioinformatics* 17:291.
  [doi:10.1186/s12859-016-1083-9](https://doi.org/10.1186/s12859-016-1083-9)
- Bandura DR and others (2009). Mass cytometry: technique for real time
  single cell multitarget immunoassay based on inductively coupled
  plasma time-of-flight mass spectrometry. *Anal Chem* 81:6813-6822.
  [doi:10.1021/ac901049w](https://doi.org/10.1021/ac901049w)
- Baumann Z and others (2024). Optimized full-spectrum flow cytometry
  panel for deep immunophenotyping of murine lungs. *Cell Rep Methods*
  4:100885.
  [doi:10.1016/j.crmeth.2024.100885](https://doi.org/10.1016/j.crmeth.2024.100885)
- Chang MY and others (2023). Multicompartmental analysis of the murine
  pulmonary immune response by spectral flow cytometry. *Am J Physiol
  Lung Cell Mol Physiol* 325:L518-L535.
  [doi:10.1152/ajplung.00317.2022](https://doi.org/10.1152/ajplung.00317.2022)
- den Braanker H, Bongenaar M, Lubberts E (2021). How to prepare
  spectral flow cytometry datasets for high dimensional data analysis: a
  practical workflow. *Front Immunol* 12:768113.
  [doi:10.3389/fimmu.2021.768113](https://doi.org/10.3389/fimmu.2021.768113)
- Finak G and others (2014). OpenCyto: an open source infrastructure for
  scalable, robust, reproducible, and automated, end-to-end flow
  cytometry data analysis. *PLoS Comput Biol* 10:e1003806.
  [doi:10.1371/journal.pcbi.1003806](https://doi.org/10.1371/journal.pcbi.1003806)
- Grant R and others (2021). Quantifying operator subjectivity within
  flow cytometry data analysis as a source of measurement uncertainty
  and the impact of experience on results. *PDA J Pharm Sci Technol*
  75:33-47.
  [doi:10.5731/pdajpst.2019.011213](https://doi.org/10.5731/pdajpst.2019.011213)
- Maecker HT and others (2005). Standardization of cytokine flow
  cytometry assays. *BMC Immunol* 6:13.
  [doi:10.1186/1471-2172-6-13](https://doi.org/10.1186/1471-2172-6-13)
- Nguyen R and others (2013). Quantifying spillover spreading for
  comparing instrument performance and aiding in multicolor panel
  design. *Cytometry A* 83:306-315.
  [doi:10.1002/cyto.a.22251](https://doi.org/10.1002/cyto.a.22251)
- Parks DR, Roederer M, Moore WA (2006). A new “Logicle” display method
  avoids deceptive effects of logarithmic scaling for low signals and
  compensated data. *Cytometry A* 69:541-551.
  [doi:10.1002/cyto.a.20258](https://doi.org/10.1002/cyto.a.20258)
- Perfetto SP and others (2006). Amine reactive dyes: an effective tool
  to discriminate live and dead cells in polychromatic flow cytometry.
  *J Immunol Methods* 313:199-208.
  [doi:10.1016/j.jim.2006.04.007](https://doi.org/10.1016/j.jim.2006.04.007)
- Roca CP and others (2021). AutoSpill is a principled framework that
  simplifies the analysis of multichromatic flow cytometry data. *Nature
  Communications* 12:2890.
  [doi:10.1038/s41467-021-23126-8](https://doi.org/10.1038/s41467-021-23126-8)
- Roederer M (2001). Spectral compensation for flow cytometry:
  visualization artifacts, limitations, and caveats. *Cytometry*
  45:194-205.
  [doi:10.1002/1097-0320(20011101)45:3\<194::AID-CYTO1163\>3.0.CO;2-C](https://doi.org/10.1002/1097-0320(20011101)45:3%3C194::AID-CYTO1163%3E3.0.CO;2-C)
- Santegoets SJ and others (2015). Monitoring regulatory T cells in
  clinical samples: consensus on an essential marker set and gating
  strategy for regulatory T cell analysis by flow cytometry. *Cancer
  Immunol Immunother* 64:1271-1286.
  [doi:10.1007/s00262-015-1729-x](https://doi.org/10.1007/s00262-015-1729-x)

## Session information

[`sessionInfo`](https://rdrr.io/r/utils/sessionInfo.html)`(``)`` ``#> R version 4.6.2 (2026-10-29)`` ``#> Platform: x86_64-pc-linux-gnu`` ``#> Running under: Ubuntu 26.04.1 LTS`` ``#> `` ``#> Matrix products: default`` ``#> BLAS: /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 `` ``#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so; LAPACK version 3.12.0`` ``#> `` ``#> locale:`` ``#> [1] LC_CTYPE=C.UTF-8 LC_NUMERIC=C LC_TIME=C.UTF-8 `` ``#> [4] LC_COLLATE=C.UTF-8 LC_MONETARY=C.UTF-8 LC_MESSAGES=C.UTF-8 `` ``#> [7] LC_PAPER=C.UTF-8 LC_NAME=C LC_ADDRESS=C `` ``#> [10] LC_TELEPHONE=C LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C `` ``#> `` ``#> time zone: UTC`` ``#> tzcode source: system (glibc)`` ``#> `` ``#> attached base packages:`` ``#> [1] stats graphics grDevices utils datasets methods base `` ``#> `` ``#> other attached packages:`` ``#> [1] BiocStyle_2.42.0`` ``#> `` ``#> loaded via a namespace (and not attached):`` ``#> [1] digest_0.6.39 desc_1.4.3 R6_2.6.1 `` ``#> [4] bookdown_0.48 fastmap_1.2.0 xfun_0.64 `` ``#> [7] cachem_1.1.0 knitr_1.53 htmltools_0.5.9 `` ``#> [10] rmarkdown_2.33 lifecycle_1.0.5 cli_3.6.6 `` ``#> [13] sass_0.5.0 pkgdown_2.2.1 textshaping_1.1.0 `` ``#> [16] jquerylib_0.1.4 systemfonts_1.3.6 compiler_4.6.2 `` ``#> [19] tools_4.6.2 ragg_1.6.0 bslib_0.12.0 `` ``#> [22] evaluate_1.0.5 yaml_2.3.12 BiocManager_1.30.27`` ``#> [25] otel_0.3.0 jsonlite_2.1.0 rlang_1.3.0 `` ``#> [28] fs_2.1.0`
