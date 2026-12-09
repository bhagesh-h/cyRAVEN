# Limitations

What a result can and cannot support, and what is left out on purpose.

## When something looks wrong

| Symptom | Open first |
|----|----|
| Frequencies near zero everywhere | `thresholds_used.csv`, `source` column |
| A population is missing | `staining_qc.csv`, `lineage_staining.csv`, then `gating_qc.png` |
| More panels than expected | `--list-channels`; then `--ignore-channels` |
| An expected comparison is absent | `design_feasibility.csv` |
| A difference looks too good | `threshold_drift_stats.csv`, then `difference_over_gate_u` |
| Batch correction ran, or did not | `batch_correction.csv` |

## Limitations

| Limitation | Consequence | What to do |
|----|----|----|
| Up to an early 1.0.0 image, a sample failing staining QC on a sheet without `is_control` could become the unstained reference | every cut in its panel became its 99.5th percentile; populations collapsed with no warning. Two pulls of `bhagesh/cyraven:1.0.0` can differ | If most `source` values in `thresholds_used.csv` are `control_q995`, find which sample supplied the reference. Fixed; `--discover-controls` restores the old behaviour |
| Automated gates are validated on held-out cells and held-out donors, never against an independent expert gating of the same cells | the defaults (`min_rel_depth` in [`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md), among others) may suit some cohorts better than others; a learned gate is not evidence a population is real | read `f1_min`, not the median: on a 21-donor cohort three clusters had median F1 0.987, 0.731, 0.189 and worst-donor F1 0.953, 0.111, 0.008 |
| The mixed-effects abundance model is opt-in and abundance only | without `--mixed-model` the paired tests drop donors with missing visits; marker expression has no mixed model | add `--mixed-model` (with `--mixed-random acquisition_date` for day as a crossed random effect). Its bootstrap p bottoms out at 1/(n+1), so raise `--mixed-bootstrap` when many populations are corrected together. CytoGLMM (Seiler et al. 2021) models marker expression within one cell type |
| One convex polygon per learned population | a label made of two separate clusters gets one large, imprecise polygon | check `spec_gaps.csv` (`--explore --maybe-learn`) |
| FMO disagreement is reported, not enforced | a run proceeds when `fmo_agreement.csv` shows a cut more than about three uncertainties from its FMO | read `fmo_agreement.csv` |
| Spectral unmixing adds autofluorescence channels per acquisition | twelve comparable files can become seven panels, each with its own scale and cuts; nothing fails | run `--list-channels` first; it prints the `--ignore-channels` pattern |
| Unmixing is checked per marker pair only | `residual_spillover_pairs.csv` finds a residual spillover that grows with the source; poor reference spectra or misattributed autofluorescence that move every channel together are not detected | check unmixing in the acquisition software; `panel_spectral_complexity.csv` names the pairs the library spectra predict to be hardest |
| A tail-gate cut can sit above the positive cells of a marker most cells carry | the population reads near 0% (CD16 above the neutrophils on whole blood) | `thresholds: {MARKER: {tail: lower}}`, a fixed cut, or a `parent:` |
| Batch correction fits its maps on the data | batch-specific biology is partly absorbed; per-sample cuts are not corrected (they are batch-local) | read `batch_group_confounding.csv` first |
| The worked examples use one demonstration cohort | larger panels, spectral data and three-group designs are covered by tests, not by a worked example |  |

## Not included

### Packages

| Package | Why not |
|----|----|
| AutoSpill, CytoNorm | GitHub-only, which breaks the image’s dated snapshot. CytoNorm is file-based; its method (one map per cell type) is `--batch-method cluster` |
| fdaNorm, gaussNorm | unsupported; fdaNorm is gone from recent flowStats |
| flowTrans | the cofactor is already derived; long-standing biexponential bug |
| ggcyto, flowViz | one figure system already |
| Rtsne | UMAP only; two embeddings invite comparing things that are not comparable |
| diffcyt, CATALYST | they test clusters defined on the subsample. Their edgeR test on the gated populations’ counts is available as `--edger`, limma as `--state-test limma` |
| FastPG, Rphenograph | FlowSOM is a cross-check here; Phenograph is not on CRAN or Bioconductor |
| openCyto | applies one template uniformly, the approach per-sample cuts replace |
| flowAI, flowClean | they remove events; here removal is reported first. PeacoQC is available with `--peacoqc` |
| PICAFlow, CytoPipeline, CytoExploreR | whole workflows, not components |
| CytoML, flowWorkspace | **deferred**: reading FlowJo `.wsp` gates into `--external-labels`. Both already come with PeacoQC |

### Capabilities

| Capability | Why not | Revisit when |
|----|----|----|
| Harmony, CytoNorm-style reference normalisation | neither refuses when batch and group overlap | reference-based normalisation across instruments is needed |
| Data-determined cluster count | it becomes one more thing the significance count depends on; `--explore-k` is recorded as a setting | the cluster count is the question |
| limma-voom; GLMM by default | rank tests suit single-digit groups; the GLMM is opt-in (`--mixed-model`) | about fifteen samples per group |
| Per-marker cofactor as default | on whole blood the worst-sample error rose from 2.1 to 3.9 points with mean Spearman unchanged (0.64); on PBMC it emptied CD4 T cells in 3 of 30 samples. Its estimate assumes negatives centred at zero. Available as `--per-marker-cofactor`; logicle fits its width per channel | a per-channel estimate without that assumption (flowVS) scores better on both cohorts |
| Trajectory inference | blood panels measure mostly terminal populations; a trajectory is always returned | the panel resolves a developmental axis (cyCONDOR has diffusion maps and Slingshot) |
| Classifier label transfer | a classifier reproduces its training labels’ errors and cannot be read; a gating strategy can be inspected, exported and scored per donor | an externally annotated reference exists |
| Reading FlowJo gates | needs CytoML and flowWorkspace; export works without them (`--export-gates`, `--flowjo-export`) | manual FlowJo gates are needed as input |
| Cell-level p-values | degrees of freedom would come from acquisition time; `subcluster_marker_shifts.csv` gives effect sizes only |  |
| Computing a compensation matrix | belongs in acquisition software; `--spillover` applies one, `--single-stains` computes the spreading matrix |  |
| Automatic event removal | impact is reported first; `--drop-unstable-events`, `--peacoqc` |  |
| A GUI | a run is one recorded command |  |
| Benchmarks on public expert-gated data | third-party FCS is not stored in this repository; needs an external harness |  |

### Methods survey to August 2026

| Method | Adds | Status |
|----|----|----|
| [staRgate](https://bioconductor.org/packages/release/bioc/html/staRgate.html) (MIT) | gating against a unimodal background, the case cyRAVEN gives a tail gate; 0.97 concordance with manual gating on 266 subpopulations | worth adopting |
| [CompensAID](https://www.bioconductor.org/packages/release/bioc/html/CompensAID.html) (GPL-3) | a validated rule for wrong compensation controls, where `trend_rho` uses an unvalidated cut | worth adopting |
| [CytoScan](https://www.biorxiv.org/content/10.1101/2025.09.24.678276v1) (preprint) | between-file anomaly detection; cyRAVEN’s acquisition QC is within-file | worth adopting |
| [CytoMDS](https://onlinelibrary.wiley.com/doi/10.1002/cyto.a.24921) (GPL-3) | which channels make a batch differ | worth adopting |
| [Rajwa & Roederer 2025](https://onlinelibrary.wiley.com/doi/10.1002/cyto.a.24972) | effective rank, information efficiency, Cramer-Rao bound from the spillover matrix | worth adopting |
| sccomp | differential variability; pulls Stan into the image | declined |
| propeller | variance borrowed across populations; worth offering beside the rank tests | declined for now |
| [CytoBatchFlagR](https://onlinelibrary.wiley.com/doi/10.1002/cyto.a.70024) | CC BY-NC-ND forbids redistribution; overlaps existing checks | declined |
| [flowMagic](https://github.com/semontante/flowMagic) | 65% accuracy on rare populations; a trained model is not auditable | declined |
| GPCT | outcome prediction, a different question | declined |

Unchanged in that period: MIFlowCyt, Gating-ML 2.0, FCS 3.2, the third
edition of the Cossarizza EJI guidelines. There is no published guidance
for statistics on cohorts under 20; the approach here (rank tests,
Cliff’s delta, BH within families, bootstrap intervals, the reachable-p
floor) follows no standard because none exists.
