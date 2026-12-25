# Limitations

Known limitations, and packages and methods that are not included.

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
| Up to an early image tagged 1.0.0 (the number used before 0.99.0), a sample failing staining QC on a sheet without `is_control` could become the unstained reference | every cut in its panel became its 99.5th percentile; populations collapsed with no warning. Two copies of an image tagged `1.0.0` can differ | If most `source` values in `thresholds_used.csv` are `control_q995`, find which sample supplied the reference. Fixed; `--discover-controls` restores the old behaviour |
| Automated gates are validated on held-out cells and held-out donors, never against an independent expert gating of the same cells | the defaults (`min_rel_depth` in [`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md), among others) may suit some cohorts better than others; a learned gate is not evidence a population is real | read `f1_min`, not the median: on a 21-donor cohort three clusters had median F1 0.987, 0.731, 0.189 and worst-donor F1 0.953, 0.111, 0.008 |
| The mixed-effects abundance model is opt-in and abundance only | without `--mixed-model` the paired tests drop donors with missing visits; marker expression has no mixed model | add `--mixed-model` (with `--mixed-random acquisition_date` for day as a crossed random effect). Its bootstrap p bottoms out at 1/(n+1), so raise `--mixed-bootstrap` when many populations are corrected together. CytoGLMM (Seiler et al. 2021) models marker expression within one cell type |
| One convex polygon per learned population | a label made of two separate clusters gets one large, imprecise polygon | check `spec_gaps.csv` (`--explore --maybe-learn`) |
| FMO disagreement is reported, not enforced | a run proceeds when `fmo_agreement.csv` shows a cut more than about three uncertainties from its FMO | read `fmo_agreement.csv` |
| An autofluorescence channel is recognised by its name (`AF`, `AF color 1`, `Autofluorescence`) | under another name it is taken for a marker: files with different numbers of them become separate panels, each with its own scale and cuts | run `--list-channels` first and drop it with `--ignore-channels` |
| Compensation or unmixing is checked per marker pair only | `residual_spillover_pairs.csv` finds a residual spillover that grows with the source; `unmixing_qc.csv` names a sample with at least three such pairs the others do not share, so one wrong coefficient is not enough. Poor reference spectra or misattributed autofluorescence that move every channel together are not detected from the unmixed files alone | give the raw files with `--raw-files` (least-squares unmixing only), or check unmixing in the acquisition software; `panel_spectral_complexity.csv` names the pairs the library spectra predict to be hardest |
| A tail-gate cut can sit above the positive cells of a marker most cells carry | the population reads near 0% (CD16 above the neutrophils on whole blood). In a public technical control the same cells gave naive CD4 T cells at 52 to 57% of CD4 T cells where CCR7 had a minimum and 0 to 5% where it had none. `cut_above_positive_peak` names the clear cases; dim staining is missed | `thresholds: {MARKER: {tail: lower}}`, a fixed cut, an FMO, or a `parent:` |
| A density minimum separates two groups of cells, it does not prove that the upper one is positive | simulated data with two background levels and no positive cell gave a minimum between them; none of eleven FMO tubes did | an FMO or unstained control; a minimum below the control’s limit is rejected |
| The arcsinh cofactor is taken from the samples in the run | a rerun of some samples can use another scale. On public data a 17% change left all 72 results with density minima within 1.5-fold, and moved 8 of 27 without | pass the first run’s value with `--cofactor`; the log prints it |
| The uncertainty of a cut does not cover a misplaced cut | a repeatable cut in the wrong place has a small uncertainty | read `cuts_without_minimum` and the gating figure first |
| Several limits were set on the public data sets they are then judged on | agreement on those sets is not independent proof. In eleven FMO tubes, which hold no cell positive for the missing marker, the density rule gave 0.01 to 1.2% false positives; two sets have manual labels | compare with your own manual gates (`--manual-frequencies`) |
| Mass cytometry (`--platform mass`) relies on the DNA intercalator | without 191Ir or 193Ir, debris and doublets stay in and the log warns; files are neither normalised nor debarcoded | normalise and debarcode first; read `mass_events.csv` |
| Metal spillover is bounded, not measured, without a bead matrix | `mass_spillover_positive.csv` gives the most it could explain. The route limits come from two experiments of one laboratory | measure single-stained beads and use `--spillover` |
| Dim metals on mass cytometry | a marker whose positive cells hold few ion counts has no minimum, and cells under the background are missed (CD14 on one public bone marrow set: precision 1.00, recall 0.65 to 0.74) | define the population with the markers that stained well |
| CD45-low granulocytes on mass cytometry without CD66b | the CD45 parent keeps CD45lo cells only through CD66b; with granulocytes marked another way (CD15, CD16) and CD45 at the background, they fall below the CD45 cut | put CD45 on a sensitive metal; in `gate_counts.csv`, a `cd45_pos` step that removes more than a few % of live whole-blood cells points at this |
| Batch correction fits its maps on the data | batch-specific biology is partly absorbed; per-sample cuts are not corrected (they are batch-local) | read `batch_group_confounding.csv` first |
| Anchor maps hold only for cells like the anchors | maps learned on resting cells brought stimulated cells only 10 to 25% closer and made up to 13 of 25 markers worse | anchors treated like the samples, and a second `anchor_set` to test them |
| A cytokine or other functional marker in mostly unresponsive cells has no density minimum | its cut is a tail gate, a convention: on an open ICS set it reported 26 times the manual CD107a+ count. `cuts_without_minimum` names such cuts, but the group tests still use the frequency | declare the unstimulated well in `background_sample`, or an FMO |
| A bright population under 0.2% of events, or on a plateau with no minimum, gets a tail gate | CD34+ progenitors in a CyTOF bone-marrow file came out at 10% of cells | an FMO tube, or a `thresholds:` entry for that marker |
| A panel without CD45 | the CD45 gate is skipped and every live cell is the parent; columns named `pct_of_cd45_pos` then hold percent of live cells (`parent_is_all_live` marks it) | read percentages as of live cells, or add CD45 |
| A tail-gate cut on a channel that receives spreading | spread negative cells land above the cut, so an “above” frequency is an upper bound (`cut_on_spread_receiver`) | an FMO tube for that marker |
| The live-share check cannot tell a misplaced live gate from real differences in viability | in tissue digests one sample in four was flagged at 15.1 points from its tissue’s median | look at the viability plot in `gating_qc.png` before excluding anything |
| The scale-outlier and two-group checks compare all samples of a panel, whatever their tissue | with several tissues in one run, a tissue difference is reported as two groups or as outliers (the spleen’s F4/80 cut, at a density minimum, against five other mouse tissues) | read these warnings against the `tissue` column; they are a reason to look, not to exclude |
| `--peer-cuts` uses other tissues’ cuts where a tissue has too few samples | the replacement then carries the other tissues’ autofluorescence and negative populations: a single bone marrow’s F4/80 tail cut (2.30) took the other tissues’ median (0.98), although spleen had its own minimum at 2.34. The `reason` in `gate_adjustments.csv` says so | run at least four samples of each tissue, or give an FMO |
| The worked examples are small | the [Gallery](https://bhagesh-h.github.io/cyRAVEN/articles/gallery.html) has two groups of five donors on conventional flow cytometry, and spectral data for batches and unmixing. Designs with three groups or repeated visits are covered by tests, not by a worked example |  |
| `--compute-spillover` refuses some usable controls | it is meant to refuse rather than guess. On 76 cell controls recorded on spectral instruments, 28 of the 48 refused ones were within 0.03 of the known values, and 2 of 6 on a conventional cell set. It needs one control per stained detector and does not correct for differences between beads and cells | a bead or bright-cell control, or check `spillover_matrix_unconfirmed.csv` and pass it with `--spillover` |

## Not included

### Packages

| Package | Why not |
|----|----|
| AutoSpill, CytoNorm | GitHub-only, which breaks the image’s dated snapshot. AutoSpill’s regression is used by `--compute-spillover`. CytoNorm is file-based; its method (one map per cell type) is `--batch-method cluster`, and its use of control samples is `--batch-method anchor` with one map per marker: maps per cluster were only 2 to 10% better on public anchors |
| fdaNorm, gaussNorm | unsupported; fdaNorm is gone from recent flowStats |
| flowTrans | the cofactor is already derived; long-standing biexponential bug |
| ggcyto, flowViz | one figure system already |
| Rtsne | UMAP is the only embedding offered; distances in UMAP and t-SNE maps cannot be compared with each other |
| diffcyt, CATALYST | they test clusters defined on the subsample. Their edgeR test on the gated populations’ counts is available as `--edger`, limma as `--state-test limma`. `--export-catalyst` writes the gated cells for both |
| FastPG, Rphenograph | FlowSOM is a cross-check here; Phenograph is not on CRAN or Bioconductor |
| openCyto, flowDensity | they also gate each sample from its own data. Used directly they would replace the config file and its cuts, not add to them; openCyto’s tail gate and t-mixture gate are followed here |
| flowAI, flowClean | they remove events; here removal is reported first. PeacoQC is available with `--peacoqc` |
| PICAFlow, CytoPipeline, CytoExploreR | whole workflows, not components |
| CytoML, flowWorkspace | **deferred**: reading FlowJo `.wsp` gates into `--external-labels`. Both already come with PeacoQC |

### Capabilities

| Capability | Why not | Revisit when |
|----|----|----|
| Harmony | it does not refuse when batch and group overlap. With anchor samples use `--batch-method anchor` |  |
| Data-determined cluster count | it becomes one more thing the significance count depends on; `--explore-k` is recorded as a setting | the cluster count is the question |
| limma-voom; GLMM by default | rank tests suit single-digit groups; the GLMM is opt-in (`--mixed-model`) | about fifteen samples per group |
| Per-marker cofactor as default | on whole blood the worst-sample error rose from 2.1 to 3.9 points with mean Spearman unchanged (0.64); on PBMC it emptied CD4 T cells in 3 of 30 samples. Its estimate assumes negatives centred at zero. Available as `--per-marker-cofactor`; logicle fits its width per channel | a per-channel estimate without that assumption (flowVS) scores better on both cohorts |
| Trajectory inference | blood panels measure mostly terminal populations; a trajectory is always returned | the panel resolves a developmental axis (cyCONDOR has diffusion maps and Slingshot) |
| Classifier label transfer | a classifier reproduces its training labels’ errors and cannot be read; a gating strategy can be inspected, exported and scored per donor | an externally annotated reference exists. `--external-labels` uses one only to count disagreements |
| Reading FlowJo gates | needs CytoML and flowWorkspace; export works without them (`--export-gates`, `--flowjo-export`) | manual FlowJo gates are needed as input |
| Cell-level p-values | degrees of freedom would come from acquisition time; `subcluster_marker_shifts.csv` gives effect sizes only |  |
| Automatic event removal | impact is reported first; `--drop-unstable-events`, `--peacoqc` |  |
| A graphical interface | cyRAVEN runs from the command line or R, so that every setting of a run is recorded |  |
| Benchmarks on public expert-gated data | third-party FCS is not stored in this repository |  |

## Session information

[`sessionInfo`](https://rdrr.io/r/utils/sessionInfo.html)`(``)`` ``#> R version 4.6.2 (2026-10-29)`` ``#> Platform: x86_64-pc-linux-gnu`` ``#> Running under: Ubuntu 26.04.1 LTS`` ``#> `` ``#> Matrix products: default`` ``#> BLAS: /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 `` ``#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so; LAPACK version 3.12.0`` ``#> `` ``#> locale:`` ``#> [1] LC_CTYPE=C.UTF-8 LC_NUMERIC=C LC_TIME=C.UTF-8 `` ``#> [4] LC_COLLATE=C.UTF-8 LC_MONETARY=C.UTF-8 LC_MESSAGES=C.UTF-8 `` ``#> [7] LC_PAPER=C.UTF-8 LC_NAME=C LC_ADDRESS=C `` ``#> [10] LC_TELEPHONE=C LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C `` ``#> `` ``#> time zone: UTC`` ``#> tzcode source: system (glibc)`` ``#> `` ``#> attached base packages:`` ``#> [1] stats graphics grDevices utils datasets methods base `` ``#> `` ``#> other attached packages:`` ``#> [1] BiocStyle_2.42.0`` ``#> `` ``#> loaded via a namespace (and not attached):`` ``#> [1] digest_0.6.39 desc_1.4.3 R6_2.6.1 `` ``#> [4] bookdown_0.48 fastmap_1.2.0 xfun_0.64 `` ``#> [7] cachem_1.1.0 knitr_1.53 htmltools_0.5.9 `` ``#> [10] rmarkdown_2.33 lifecycle_1.0.5 cli_3.6.6 `` ``#> [13] sass_0.5.0 pkgdown_2.2.1 textshaping_1.1.0 `` ``#> [16] jquerylib_0.1.4 systemfonts_1.3.6 compiler_4.6.2 `` ``#> [19] tools_4.6.2 ragg_1.6.0 bslib_0.12.0 `` ``#> [22] evaluate_1.0.5 yaml_2.3.12 BiocManager_1.30.27`` ``#> [25] otel_0.3.0 jsonlite_2.1.0 rlang_1.3.0 `` ``#> [28] fs_2.1.0`
