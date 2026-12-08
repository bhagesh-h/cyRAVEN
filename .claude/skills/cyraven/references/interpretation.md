# Reading a cyRAVEN result

The order below is not arbitrary: each stage can invalidate every stage after it,
so working backwards from the p-values wastes time on results that were already
dead.

Sections 1 to 3 reject most compromised runs. Read them first, every time.

**`report.html`** indexes everything below in this order and is the fastest way
in. It is written by default, numbers every section, figure and table, and has a
search bar that also searches table rows.

## 0. Was the acquisition stable?

**`acquisition_qc.csv`**, **`acquisition_qc.png`**, **`acquisition_qc_impact.csv`**

Every number for a sample is derived from its pooled events, which holds only if
the instrument behaved the same way throughout. A clog, bubble or drift makes a
file two instruments over its run and one threshold suits neither half.

The Time channel is binned into equal-width intervals; a sustained trough is a
clog, a spike a bubble, a step a settings change.

**Nothing is removed.** Read `pct_delta_if_cleaned` in the impact table against
`u_pct_points` for the same population: a visible anomaly that moves no
population by more than its own gate uncertainty does not need re-acquiring.
`--drop-unstable-events` performs the exclusion and changes every count;
`--peacoqc` removes PeacoQC's flagged events instead (`peacoqc_summary.csv`).

A file with no Time channel is reported as such, not as stable.

## 1. Did the gates land in the right place?

**`recon_diagnostics.png`, `gating_qc.png`**: written unconditionally. Per
sample: the scatter gate boundary, the singlet band, and every marker threshold
drawn on the density it came from.

A threshold sitting on a distribution shoulder rather than a minimum is visible
here and **in no downstream table**. Nothing else in the run can tell you.

Stop here if the gates are wrong. Every number below inherits them.

**`gate_adjustments.csv`**: written under `--auto-fix-gates`, and empty
otherwise. One row per hierarchy gate that was skipped because its threshold came
from `quantile_fallback`, carrying the threshold that was *not* applied and the
reason. Read it as the list of places the data did not support a cut.

The artefact it exists to remove has a signature you can check for without the
flag: a hierarchy gate retaining **exactly 90.00% (or exactly 10%) of its parent
in every sample** is reporting the constant `fallback_q`, not a measurement. The
direction of the comparison decides which of the two you get.

Population markers are deliberately left alone by that flag, so it repairs the
hierarchy and does not touch the reason a specification may describe very few
cells.

## 2. Is the staining usable?

**`staining_qc.csv`**: one verdict per sample. A sample with no resolvable CD45⁺
mode has no usable parent gate. It is excluded and the exclusion reported, rather
than contributing a spurious frequency to a group mean.

Three states that are easy to confuse:

| Column | Meaning |
|---|---|
| `is_control = TRUE` | An actual control tube. Excluded from testing, not a failure |
| `qc_status = "failed"` | A declared sample that failed staining QC. Its percentages carry no evidence |
| neither | An ordinary sample |

`--include-qc-failed` forces failures back in for inspection. Their
`pct_of_cd45_pos` still carries no evidence; the verdict column says which were
forced.

`--min-cd45-pct` sets the floor, default 5%.

## 3. Do the populations express what they were declared to express?

**`population_marker_heatmap.png`**: marker intensity against declared
populations, z-scored across the run.

In clustering-first analysis this figure *assigns* identity. Here identity is
already declared, so it does the inverse: a column labelled CD4 T cells that does
not show elevated CD4 and depressed CD8 **falsifies the gate that produced it**.

The figure outlines the markers each population's spec requires to be positive,
reading the same `populations:` block used for scoring, so the audit cannot
diverge from the definitions being audited.

**`cohort_composition_heatmap.png`** normalises each group to a common notional
cell count before partitioning by population, so unequal sample numbers or
acquisition depth cannot generate the pattern.

## 4. The falsification checks

### 4.1 Threshold drift

**`threshold_drift_stats.csv`**, **`threshold_drift.png`**

Per-sample thresholding carries a specific hazard: if thresholds for a marker
differ systematically between study groups, the populations defined by that
marker are **not identically specified across the comparison**, and any abundance
difference is partly definitional rather than biological.

A flagged marker invalidates naive interpretation of every population that reads
it. No clustering method has an equivalent output, because none carries a prior
definition capable of drifting.

### 4.2 Gate uncertainty

**`threshold_uncertainty.csv`**, **`uncertainty_budget.csv`**,
**`frequency_uncertainty.png`**, **`uncertainty_budget.png`**

Threshold drift asks whether a cut sits in a different place for one group than
another. This asks the prior question: how well is it determined at all.

Each cut is re-derived from resamples of the events it was computed on
(`u_sampling`), and again across the settings that placed it: histogram
resolution, smoothing, how completely two modes must separate (`u_method`). The
two combine in quadrature per the GUM convention.

**Read `bootstrap_valley_rate` before `u_combined`.** A cut recovered in every
resample marks a real boundary. One recovered in half of them was found by
histogram noise that happened to clear the depth rule, and both are written to
`thresholds_used.csv` in exactly the same way. Below about 0.8, treat the
threshold as unresolved rather than imprecise.

`uncertainty_budget.csv` says which threshold each population's uncertainty comes
from. The CD45 parent gate is a term in every population, because displacing it
moves cells into and out of the denominator all of them are expressed against.
Expect it to be the largest contributor; that is what the operator-variability
literature reports for manually gated data too.

`frequency_uncertainty.png` puts the two quantities side by side: the spread
between samples, and the bar within each. **Where the bars are as wide as the
scatter, the variation on display is the cut moving, not the biology.**

None of this alters a threshold. The value in `thresholds_used.csv` is
`density_valley()` at its defaults on the real events either way; the
perturbation runs on copies. `--no-uncertainty` reproduces the previous output
byte for byte.

The comparison worth making: operator studies following the same convention
report expanded uncertainty rising from about 12% on a three-gate strategy to
about 16% on a five-gate one, with the first gate contributing most (Grant et
al., 2021, *Methods Protoc* 4:24).

### 4.3 Cluster concordance

**`cluster_gate_agreement_clusters.csv`**,
**`cluster_gate_agreement_populations.csv`**: requires `--cluster`.

A self-organising map clustering of the same cells, computed without reference to
the specification, then cross-tabulated. Four configurations are diagnostic:

| Pattern | Reading |
|---|---|
| Cluster mostly one declared label | Concordant. Spec and data agree |
| Cluster dominated by the unassigned label | **A population the spec does not describe.** Supervised analysis cannot produce this finding on its own |
| One label spread across several clusters | Definition coarser than the phenotypic structure. If the subsets move in opposite directions, the aggregate reports no change |
| Label holds far fewer cells than the cluster it dominates | **Misplaced threshold.** If CD4 T cells score 0.3% while a 20% cluster is CD4-bright and unassigned, the population is there and the Boolean rule is rejecting it |

The last one is the diagnosis a frequency table structurally cannot deliver.

#### Under `--explore`, the same question with better instruments

**`explore_cluster_identity.csv` / `.png`**: clusters as rows, declared
populations as columns, grouped by the population each cluster best matches. The
match is scored by **F1, not by the largest overlap**. A cluster of 500 cells
holding 300 CD4 T cells has CD4 as its plurality even when those are 5% of every
CD4 T cell in the run -- the label describes the cluster, but the cluster does not
describe the label. F1 is high only when both hold, with precision and recall
beside it so a disagreement is legible (Weber & Robinson, Cytometry A
2016;89:1084-1096).

**`explore_cluster_subsets.csv`**: each cluster named from its own marker
profile, restricted to the subsets the panel can actually resolve. The
annotation attaches to the cluster, never to the cell, and changes no declared
output.

**`explore_findings.csv` / `spec_gaps.csv`**: which clusters no declared
population covers. Under `--maybe-learn`, `suggested_config_next_run.yaml` is the
declared spec plus a draft entry per uncovered cluster, runnable but
uncurated -- placeholder names, and nothing in the run that writes it uses it.

**The two heatmaps disagree on purpose.** `explore_cluster_heatmap.png` is the
share of each cluster above *that sample's own threshold*;
`explore_cluster_median_heatmap.png` is scaled median expression. Where
thresholds are weak a cluster can read uniformly negative on the first and be
cleanly separated on the second, and that difference is a statement about the
gate rather than about the cells. The median view needs no threshold, so it is
the one to compare against a tool with no gating step.

### 4.4 Gate geometry and transferability

**`cluster_gate_proposals.csv`**, **`cluster_gate_polygons.csv`**,
**`cluster_gate_strategy_<k>.png`**: requires `--explain-clusters`.

Converts "cluster 7 matches nothing" into gate geometry a cytometrist can draw:
the two most discriminating markers, a convex polygon in that plane, then
recurse. Convex polygons rather than rectangles because CD4/CD8, CD14/CD16 and
FSC-A/FSC-H all separate along oblique boundaries, and a rectangle on an oblique
boundary must either admit contaminants or reject real cells.

Every metric is computed on events held out of the fit, with the resubstitution
value printed beside it. Eight free half-planes can memorise a few thousand
events, so the gap between the two quantifies overfitting.

Descriptive only. No p-value; scored frequencies and test results are identical
whether it runs or not.

**`gate_transferability.csv`**, **`gate_transferability_summary.csv`**: requires
`--external-labels`.

Refits the whole strategy with one donor withheld and scores it on that donor,
once per donor.

**Read `f1_min`, not `f1_median`.** Cells held out of a fit come from the same
donors, acquired in the same tubes on the same day, so they share every source of
between-donor variation the gate will meet in use. A strategy can score an
excellent held-out F1 on *cells* and fail on the next patient. A gate scoring 0.9
on every donor and a gate scoring 1.0 on nine donors and 0.1 on one share a
median and are not the same gate.

`--transfer-max-donors` (8) and `--transfer-max-cells` (20000) bound the cost:
every fold refits, so it is one fit per donor per label. The donor subset is
drawn at random rather than taken as the largest donors, because a worst-donor
statistic computed on the best-represented donors is optimistic in exactly the
direction that matters. Both caps are logged when they bind.

## 5. The results

### 5.1 Abundance

**`population_frequencies.csv`**: `pct_of_cd45_pos` per sample per population,
with `u_pct_points`, `pct_lo`, `pct_hi` from the gate uncertainty.

**Report `pct_of_cd45_pos`. Never report `count`.** `count` is an event count. It
depends on acquisition duration and `--max-events-per-file`, so it is not
comparable between samples and is not a cell number. `cells_per_ul` appears only
when the patient table supplies `wbc_per_ul`.

**`group_comparison_stats.csv`**. Wilcoxon rank-sum or Kruskal-Wallis,
aggregated to one value per sample before testing so donors are the replicates,
not cells.

Read the columns in this order:

1. **`p_adj_BH`** (Benjamini-Hochberg, within test family). Not `p_value`.
2. **`cliffs_delta`**: how large the difference is relative to between-donor
   spread.
3. **`difference_over_gate_u`**: how many multiples of the gate's own
   uncertainty the difference amounts to. **Below 1, the groups differ by less
   than the distance the cut itself travels under resampling.**
4. **`difference_over_total_u`**: the same against gate placement and counting
   together. Always the smaller of the two, and the one to act on where they
   disagree.

A result surviving all four is one where the groups differ, the difference is
large relative to donor variation, and it is larger than both the distance the
gate can move and the noise in the count.

**`group_differences.png`** is the same table as one figure: Cliff's delta against
-log10 p, one point per population. Use it to decide which panel of
`group_comparison.png` to read carefully, then read that panel.

It carries one thing the table does not. The dot-dash line is the smallest p-value
the design can produce at all: a rank-sum test has `choose(n1 + n2, n1)` equally
likely rank arrangements under the null, so nothing below `2 / choose(n1 + n2, n1)`
is reachable -- 0.016 at 4 against 5. Where that line sits **above** the p = 0.05
line, no population can be significant however cleanly the groups separate, and an
empty upper region says nothing about the biology. Check it before reporting a null
result: "nothing differed" and "this design cannot detect a difference" are
opposite conclusions that look identical on every other figure.

### 5.1a Was there enough to count?

Placement and sufficiency are separate guarantees. A cut through a wide empty gap
is well determined however few cells lie beyond it, so `u_pct_points` can be tiny
for a population built on nine events.

| Column | Reading |
|---|---|
| `u_pct_points` | Gate placement only. What it always meant |
| `u_counting_pct_points` | What the frequency carries from its event count (Wilson half-width at 1σ) |
| `u_total_pct_points` | The two in quadrature |
| `lod_pct`, `loq_pct` | Twenty and fifty events as a percentage of that sample's parent gate |
| `detection` | `quantified`, `detected, below LOQ`, or `below LOD` |

**`detection_limits.png`** counts, per population, how many samples clear each
limit. A population mostly below the limit of quantification cannot be rescued by
re-gating. The numerator is small because few cells were acquired, so the fix is
a longer acquisition or a higher `--max-events-per-file`. A population split
across the limit is the dangerous one: its group difference can be produced
entirely by which samples happened to clear it.

Both limits are computed against the parent-gate events **this run** saw, so
subsampling raises them proportionally. That reports the resolution of the
analysis actually performed, not of the files on disk.

`--lod-events` (20) and `--loq-events` (50) change the conventions.

`difference_over_gate_u` is a screen, not a test. The uncertainty is partly shared
across the run (one panel, one transform, one placement rule), so it cancels in
part when a difference is taken and the ratio is conservative. Below 1 is a
reason to open `threshold_uncertainty.csv` before interpreting, not grounds to
discard.

### 5.2 Compositionality

**`compositional_concordance.csv`**

Population percentages within a sample sum to 100 and cannot vary independently.
A genuine granulocyte expansion mechanically depresses every lymphocyte
percentage, and those depressions test significant while absolute lymphocyte
counts per microlitre are unchanged.

Both parameterisations are tested, raw percentages and centred log-ratio, and
each result is classified:

| Class | Reading |
|---|---|
| `robust_to_composition` | Survives both. Supports interpretation as an independent change |
| `raw_only__possible_composition_artefact` | Significant on percentages, not on log-ratios. The configuration above |
| `clr_only__was_masked_by_composition` | The converse: an independent change hidden by the constraint |

The log-ratio does not recover absolute abundance. Proportional expansion of
every population leaves the composition invariant and is undetectable in
frequency data by construction. Distinguishing expansion from relative expansion
needs a measured cell number.

**The escapes, in order of preference.** `wbc_per_ul` from a haemogram gives
`cells_per_ul`, but it is keyed by patient and therefore cannot change between
that patient's timepoints. `--total-counts` gives `cells_absolute`, keyed by
patient **and** timepoint, and is the one that works on a repeated-measures
design.

**`total_counts_qc.png`** is read first, on its log axis -- everything derived
inherits those totals' errors, and a yield in the wrong unit lands decades off
the median there while staying invisible in the derived table.
**`total_counts_raw.csv`** is the sheet as flattened, so you can see what was
read; **`total_counts.csv`** is what matched an acquisition. Unmatched yields are
reported rather than broadcast.

**`absolute_vs_share.png`** puts the two measures side by side per population,
and is where a global depletion becomes visible as the thing a share cannot
express. `count_basis` on every row records the route.

Treat `cells_absolute` as **dual-platform**: one number from this run multiplied
by one from an instrument it never saw. Published interlaboratory CVs for that
route are roughly 20-33%, against 10-16% for single-platform bead counting, so
any difference smaller than that is unresolved. Shares are never overwritten.

### 5.3 Marker expression

**`marker_state_stats.csv`**, **`population_marker_mfi.csv`**,
**`population_mfi_summary.csv`**

Median intensity and percent positive, per sample per population per marker;
`mfi` is the same median in instrument units. `population_mfi_summary.csv` is
the cohort view: the median over donors of the per-sample medians, with its IQR,
overall and per group, drawn as `population_mfi_heatmap.png` (value in each
tile, colour scaled per marker) and `population_mfi_dotplot.png` (size = percent
positive). Compare `mfi` across runs only at matched instrument settings.

**`population_composition.csv`** / **`umap_composition.png`**: each population's
share of the embedded cells under its most specific label, so the shares sum to
100 -- unlike `population_frequencies.csv`, whose gates overlap. Do not quote a
composition share as a frequency of CD45+. The `pct_pos_<marker>` columns (the
grid right of the legend) are the percent of each population above its own
sample's threshold; a population's defining markers read near 0 or 100 by
construction. `umap_composition_<timepoint>.png` and
`population_composition_by_timepoint.csv` repeat it per visit.
Multiplicity is adjusted **within each measure**, not across both, because the
two are strongly correlated summaries of the same events and pooling them would
over-penalise every result.

Differences rather than ratios are reported for transformed intensities: arcsinh
and logicle admit negative values, on which a ratio is undefined in
interpretation and changes sign without a change in biology.

**`subcluster_marker_shifts.csv`** is the cell-level view. Effect sizes, no
p-values, hypothesis-generating. Event counts are set by acquisition duration, so
a test over pooled events derives its degrees of freedom from instrument time.

**`marker_umaps_by_group/`** is the picture that goes with those tables:
full-size UMAPs per marker, in their own folder, written by every run.
`umap_CD3.png` pools every sample, and `umap_CD3_by_<category>.png` sits beside
it for **every** category the sheet carries, not only the one named by
`--group-column`. On a cohort with timepoint, infection focus and sex that is
four files per marker.

Read them together. A split figure answers whether a marker sits differently
between categories; the pooled figure answers where the marker is at all, which
no split figure can show because each facet holds only a subset of the cells.

When reporting on this folder, say which categories were drawn: `--group-column`
governs what is tested, not what is drawn, so the figures may split by a variable
no test used. Numeric columns, identifiers and single-level columns are never
faceted, and past four categories the run names the extras in the log.

It answers a question neither of the other UMAP figures can. `umap_markers.png`
colours by intensity but pools the groups and shrinks each marker into a grid
cell, so a shift confined to one group is averaged away.
`umap_overview_by_group.png` splits by group but colours by population or
covariate, never by intensity. Within one file the colour scale is shared across
the facets and clipped to the 1st-99th percentile of the cells drawn, so a colour
difference between two panels is a real intensity difference; between files it is
not shared, because markers differ by orders of magnitude in brightness.

Panel density is comparable only because the embedding draws the same number of
cells from every sample. That also means admitting a sample with few gated cells
lowers the depth for every other sample, since the draw is set by the smallest
supply.

**`functional_markers_stats.csv`** is the same measure restricted to the
`functional_blocks:` scoping in the config, which is what makes it interpretable:
a marker is reported only where it means something. Before reading a row, check
that its marker is not one of the definers of its population. A percent positive
pinned at 100 or 0 in every sample, with zero variance and an NA or 1.0 p-value,
is that mistake and not a null result. Say so rather than reporting the null.

### 5.4 Declared ratios

**`population_ratios_stats.csv`**

A ratio of two declared populations, tested exactly as abundance is. It is worth
reading separately when both populations are percentages of the same parent,
because then a shift in either one moves both frequencies and the ratio is the
only quantity that isolates their relative change.

## 6. Confounding

### 6.1 Covariates

**`confounding_diagnostics.csv`**

A variable confounds only when it **both** differs between groups **and**
associates with the outcome **within** the groups. Either alone is inert, and
flagging either alone would raise an alarm on any study with unequal age
distributions. Both conditions are reported, with a `confounder_risk` verdict.
The outcome association is a partial Spearman correlation with group held fixed
(a rank *F* test for a categorical covariate): tested across pooled groups, a
real group difference would make any unbalanced covariate look associated.

Adjustment is opt-in and deliberately separate. At single-digit *n* per group a
model carrying group with age and sex spends most residual degrees of freedom on
nuisance terms. Where age is strongly associated with group, the parameters are
not separable at any sample size: there are no young controls from which the age
effect could be estimated independently, so the adjusted estimate extrapolates
beyond the observed range and reports an interval that does not say so.

`--rank-ancova` fits it anyway where degrees of freedom permit, labels every row
`EXPLORATORY`, and records `NOT FITTED` with a reason where they do not.

### 6.1a Clinical variables

**`clinical_association.csv`**, written by `--clinical-columns`

The opposite question from a covariate. A covariate is a nuisance screened to
decide whether a group difference can be believed; a clinical variable -- severity
score, laboratory value, outcome flag -- is the question itself. The same column
means a different analysis under each flag.

Reading order, and it matters:

1. **`clinical_variables_correlation.png`** first. p-values are adjusted within
   each variable, which assumes the variables are separate questions. Where two of
   them are strongly correlated with each other they are one question asked twice,
   and a population associated with both is one finding, not two. No correction
   repairs this.
2. **`clinical_association.png`** for every variable at once. Read the signed
   effect on the tile before the asterisk. A grey tile is a Kruskal-Wallis row
   labelled with epsilon-squared: a magnitude with no direction, because a variable
   with three unordered levels has none.
3. **`clinical_effects_<variable>.png`** for how well each effect is pinned down.
   The bar is a 95% percentile bootstrap interval. On ten patients most intervals
   span zero, and that is the finding: an effect of 0.6 whose interval runs -0.1 to
   0.9 is a lead worth powering a follow-up on, not a result. Below six samples no
   interval is written at all.
4. **`clinical_<variable>.png`** for the points, because a rank correlation of 0.8
   on nine points can be one outlier and the scatter is the only place that shows.
5. **`clinical_landscape.png`** to place one patient in the whole picture: samples
   as columns ordered by the variable, clinical strips above, populations below as
   z-scores within each row.

The `underpowered` column marks every test on fewer than ten samples. At that size
a rank test detects only very large effects, so a null result is not evidence of no
association and must not be reported as one.

This is association and **not survival analysis**. A 28-day flag is tested as the
two-group comparison it is; no time-to-event model is fitted, because the sheet
carries no follow-up time.

### 6.2 Batch

**`acquisition_design.csv`**, **`acquisition_design_checks.csv`**: always
written when the files carry `$DATE`; read from the headers, no cells involved.
The table has one row per acquisition date. The checks say what the dates do to
the design: `shared_dates` of 0 means a group shares no day with the reference
group, and no correction or stratified test can then separate the two from
acquisition date. `outside_reference_dates` means every sample of a group was
acquired before or after the whole reference group, so drift seen in the
reference group says nothing about it. `declared_batch_spans_dates` means the
`--batch-column` is not an acquisition batch (a well or plate label, for
example); the dates are then examined as well and get their own rows in the two
tables below. `control_date_distance` is how far, in days, samples lie from the
nearest control acquisition.

**`drift_over_time.csv`**, **`drift_over_time.png`**: inside the reference
group only (and only its first visit on a longitudinal sheet), each cut,
abundance and population intensity against acquisition date. Inside one group
a trend with date is the instrument, the reagents or the handling, which a
comparison between batches cannot separate from biology when batch and group
are confounded. Read `spearman_rho` for direction and `change_over_span_sd`
for size: the change over the whole span in units of the group's SD (at most
about 3.5 for a linear trend). `interval_excludes_zero` uses a bootstrap
interval for the Theil-Sen slope; with ten samples it is wide, so this is read,
not gated on. The figure is a Levey-Jennings chart of the cuts: filled points
are the reference samples, open points everyone else.
`drift_over_time_outside.csv` lists samples of other groups acquired outside
the reference dates: the trend cannot be
carried over to them.

**`shared_day_sensitivity.csv`**: each group against the reference on the
acquisition days that hold both, by the van Elteren test (ranks within day,
p by permuting labels within days). Compare `diff_shared_days` with
`diff_all_samples`: a difference that shrinks within days was partly the day.
`n_group` and `n_reference` are the samples left of `n_group_all` and
`n_reference_all`. Read `min_attainable_p` before `p_shared_days`: with three
days of one control each it is 0.125, and no result can reach 0.05. A row with
`n_days` 0 says the comparison is not separable from acquisition date. Not run
on repeated measures. A sensitivity analysis beside the main tests, never a
replacement.

**`mixed_abundance_stats.csv`** (`--mixed-model`): a binomial GLMM per
population over visits, every sample included, so donors with missing visits
still count. `row` is `coefficient` (one per level against the reference: a
logit, so exp(estimate) is the odds ratio, with a 95% Wald interval) or `term`
(the test of the visit, a between-donor group, or their interaction). Read
`p_bootstrap` and `p_adj`, not `p_lrt`: on 13 donors the chi-squared `p_lrt`
rejected 7-18% of null data sets at 0.05. `p_bootstrap` cannot go below
1/(n+1) for `--mixed-bootstrap` n. `singular` TRUE means a random-effect
variance was estimated at zero, common with `--mixed-random acquisition_date`
when days explain little; the fixed-effect test still holds. A group that varies
within a donor is not fitted as a group.

**`batch_mixing_stats.csv`**, **`batch_group_confounding.csv`**: from
`--batch-column`, or from the FCS `$DATE` when none is given. `batch_column`
names which.

Two quantities, both required:

**Magnitude.** iLISI against a permutation null. The null is necessary because
the attainable score depends on the number and relative sizes of the batches, so
an absolute iLISI means nothing on its own.

**Separability.** Cramér's *V* between batch and study group. Where patients and
controls were acquired in distinct periods, *V* approaches 1 and batch is not
distinguishable from the comparison of interest.

**Which channel.** Both quantities above describe the shared embedding and name
no marker, so neither corresponds to an action at the bench.

**`marker_batch_drift.csv`** compares each marker's distribution between batches
by Earth Mover's distance. Read `emd_over_mad`, the distance divided by the
marker's own pooled MAD, which is the form comparable across markers. At or above
0.5 the marker is flagged; `worst_pair` names the two batches.

**`threshold_batch_drift.csv`** is the §4.1 threshold test grouped by batch
instead of by study group.

Both are needed. A threshold is one number per sample, so it registers only drift
that moves the cut. A marker can change its spread, grow a tail, or lose the
separation between its modes while the density minimum between them stays exactly
where it was. The distributional test sees that, the threshold test cannot.

A flag in either is a statement about the assay, not the donors, **unless**
Cramér's *V* is high, in which case neither separates a reagent lot from biology.

`--correct-batch` aligns each marker across batches by monotone quantile mapping;
monotonicity means within-batch cell ordering cannot change, so location and
scale move without structure being invented. Each study group is aligned
towards the mean of its quantiles over the batches every group was measured
in, so a group difference survives and groups measured in different batches
stay on one scale; where no batch holds every group nothing is corrected.
**Above `--batch-max-cramers-v` (default: Cohen's large association, 0.5 for two
levels) correction is refused**, because at that level of confounding
removing the batch effect and removing the biological effect are the same
operation. `--force-batch-correction` overrides and the override is recorded in
the manifest.

Correction applies to the shared embedding, the clustering and the gate-cluster
concordance. Not to per-sample frequencies, marker medians or the differential
tests. Those come from per-sample thresholds and are batch-local by
construction. The quantity a batch effect distorts is the single embedding
computed across all samples.

## 7. Conformance across runs

**`specification_conformance.csv`**: requires `--baseline`.

Every check above is internal to one run. The scale check (`scale_outlier` in
`thresholds_used.csv`, summarised in `threshold_scale_qc.csv`) compares each
threshold against the other samples of the same panel, which finds a single
deviant tube. It cannot find a cohort that moved as a whole, because the
leave-one-out peer median moves with it. After a laser service, a reagent lot
change or six months of drift, **every sample can agree with its peers and
disagree with the assay as it was validated**.

`--write-baseline` records where an accepted run placed each threshold, how
variable it was, how often it needed the fallback, and what the populations came
out at. `--baseline` measures a later run against it.

A failure is not a statement that the run is bad. It says the two runs no longer
place their cuts in the same place, so their frequencies are not the same
measurement and should not be pooled until someone has looked.

Cuts are compared in instrument units, carried through this run's transform and
the baseline's, because cofactors and logicle widths are re-derived per run.
Two verdicts are withdrawals rather than measurements: a cut whose transforms
differ and cannot both be rebuilt, and a redefined population, which is a
different population. Both read `not comparable`.

The baseline holds summaries and the specification text (no event-level or
patient data), so it belongs in version control beside the config it describes.

`--fail-on-drift` turns the verdict into an exit code, raised after every output
has been written.

## 8. Provenance and reporting

**`run_manifest.txt`**. R version, platform, the version of every package loaded
at run time, git commit and working-tree state where the code was a checkout, the
full invocation, and every option in force.

Written before the expensive stages and rewritten at completion, so an
interrupted run leaves `status: failed` rather than an absent or misleading
record.

**`miflowcyt.md`**: the same run restated against the ISAC MIFlowCyt checklist,
which *Cytometry A*, *Nature* and PLOS check at submission.

| Checklist section | Where it comes from |
|---|---|
| 1. Experiment overview | Marked `TO BE COMPLETED`; a run cannot know intent |
| 2. Specimens and reagents | Marked `TO BE COMPLETED`; clone, vendor, lot |
| 3. Instrumentation | FCS keywords: `$CYT`, `$CYTSN`, `$SYS`, `$DATE`, `$OP`, `$TOT`, and a per-panel detector table from `$PnN`/`$PnS`/`$PnV`/`$PnR`/`$PnE` |
| 4. Data analysis | The run itself: compensation state, transform and derived parameters, gate hierarchy, population spec, threshold source tally |

Two conventions worth knowing when reading it. A section that needs a human says
`TO BE COMPLETED` rather than being omitted, because an absent section reads as
one that did not apply. A keyword the file does not carry says `not recorded in
the FCS file` rather than being dropped, because a missing `$PnV` or `$SPILLOVER`
is often the explanation for something further down.

Compensation is reported as applied, absent, or **mixed**. Mixed means some files
carry a `$SPILLOVER` matrix and others do not, which is worth resolving before
the results are used.

`--no-miflowcyt` skips it.

## 9. cyRAVEN or cyCONDOR

They answer different questions on the same files.

| | cyCONDOR | cyRAVEN |
|---|---|---|
| Question | What is in the data? | Did the declaration hold? |
| Direction | Cluster, then name the clusters | Declare, then try to falsify |
| Finds a population nobody expected | Yes, that is its purpose | Only through `--cluster` |
| Says a gate is mis-specified | No prior definition to contradict | Six outputs exist for it |
| Per-sample thresholds | No | Yes, every one |
| Uncertainty on a frequency | No | Yes |
| Reads a FlowJo workspace | Yes | No |
| Trajectory / pseudotime | Yes | No, deliberately |

Use both. A cyCONDOR clustering handed to cyRAVEN through `--external-labels`
comes back as an executable gating strategy with held-out-donor performance and,
with `--export-gates`, a Gating-ML document the instrument can run. The join is on
sample and event index rather than row position, because the two tools subsample
independently and a positional join relabels every cell without raising anything.
