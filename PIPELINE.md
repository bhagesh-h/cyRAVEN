# How a cyRAVEN run flows

The diagram shows the steps of a run, the tools each step uses, the files it
reads and the results folder it writes to. Solid arrows are always run.
Dashed arrows are optional and are switched on by the option named in the box.
Results are written to `results/<step>/<format>/`, and the report and the
`.rds`, `.gz` and `.uwot` files are at the top of `results/`.

```mermaid
flowchart TD
  classDef input fill:#e8f1fb,stroke:#3b6ea5,color:#111
  classDef step fill:#fff6e0,stroke:#b5891c,color:#111
  classDef opt fill:#fafafa,stroke:#888,stroke-dasharray:4 3,color:#111
  classDef out fill:#eaf6ea,stroke:#3d8b3d,color:#111

  subgraph IN["Inputs"]
    fcs["FCS files"]
    sheet["samples.csv<br/>groups, controls, FMO tubes"]
    cfg["analysis.yaml<br/>populations to score"]
    spill["spillover.csv<br/>only if the files have no matrix"]
    ss["single-stain controls<br/>--single-stains"]
    pt["patient table<br/>--patient-table"]
    tc["total or absolute counts<br/>--total-counts, --absolute-counts"]
  end

  READ["Read and compensate<br/>flowCore read.FCS<br/>file $SPILLOVER or spillover.csv<br/>remove events at the top of a channel<br/>acquisition-time stability check"]
  PEACO["PeacoQC<br/>--peacoqc"]
  TRANS["Transform<br/>arcsinh, cofactor found per run<br/>or flowCore logicle with --transform logicle"]
  GATE["Gate each sample<br/>scatter, singlets, live, CD45+<br/>a cut per marker: density minimum,<br/>declared control or FMO 99.5th percentile,<br/>tail gate; peer cuts with --peer-cuts<br/>pair and contour gates: flowClust"]
  QC["Staining and batch checks<br/>failed stains, drift over time,<br/>batch and group overlap"]
  SCORE["Score populations<br/>rules from analysis.yaml<br/>one label per cell"]
  UNC["Uncertainty<br/>each cut re-derived on resampled events"]
  CLIN["Patient metadata<br/>clinical associations with --clinical-columns"]
  EMBED["UMAP<br/>uwot, up to the lower-quartile<br/>cell count from each sample"]
  CLUST["Clustering<br/>--cluster: FlowSOM SOM and consensus metaclustering<br/>--explain-clusters: polygon gating strategy per cluster"]
  COUNTS["Cell counts<br/>readxl for Excel files<br/>cells per microlitre"]
  STATS["Group tests, one value per sample<br/>Wilcoxon or Kruskal-Wallis, Cliff's delta,<br/>Benjamini-Hochberg, centred log-ratios<br/>edgeR, lme4 glmer with repeated samples<br/>limma with --state-test limma"]
  EXPL["Explore mode<br/>--explore: SOM and UMAP on single cells,<br/>without the CD45 gate"]
  TP["Figures per timepoint<br/>--split-by-timepoint"]
  EXP["Exports<br/>--export-catalyst: SingleCellExperiment<br/>--export-cycondor, --export-spectre<br/>--flowjo-export: flowCore write.FCS<br/>--export-gates: Gating-ML"]
  FILT["Filtered FCS files<br/>flowCore write.FCS<br/>on by default, CD45+ cells"]
  REP["Report<br/>ggplot2, patchwork<br/>run manifest, suggested config"]

  class fcs,sheet,cfg,spill,ss,pt,tc input
  class READ,TRANS,GATE,QC,SCORE,UNC,CLIN,EMBED,COUNTS,STATS,FILT,REP step
  class PEACO,CLUST,EXPL,TP,EXP opt

  fcs --> READ
  spill --> READ
  sheet --> READ
  ss -.-> READ
  READ -.-> PEACO
  READ --> TRANS
  PEACO -.-> TRANS
  TRANS --> GATE
  cfg --> GATE
  GATE --> QC
  GATE --> SCORE
  cfg --> SCORE
  SCORE --> UNC
  SCORE --> CLIN
  pt -.-> CLIN
  SCORE --> EMBED
  EMBED -.-> CLUST
  SCORE --> COUNTS
  tc -.-> COUNTS
  SCORE --> STATS
  CLIN --> STATS
  COUNTS --> STATS
  GATE -.-> EXPL
  STATS -.-> TP
  SCORE -.-> EXP
  GATE --> FILT
  QC --> REP
  STATS --> REP
  UNC --> REP
  EMBED --> REP

  o0[("00_run<br/>run_manifest.txt<br/>suggested_config_next_run.yaml")]
  o1[("01_input<br/>compensation_status.csv<br/>scatter_core.csv, margin_events.csv<br/>acquisition_qc.csv")]
  o2[("02_gating<br/>thresholds_used.csv, gate_adjustments.csv<br/>gating_qc.png, uncertainty_budget.csv")]
  o3[("03_qc<br/>staining_qc.csv<br/>lineage_staining.csv")]
  o4[("04_populations<br/>population_frequencies.csv<br/>definition_overlaps.csv")]
  o5[("05_clinical<br/>patient_metadata, clinical_*")]
  o6[("06_embedding<br/>cells_umap, umap_*.png<br/>unsupervised_clusters, cluster_gate_agreement")]
  o7[("07_counts<br/>total_counts, absolute_counts")]
  o8[("08_statistics<br/>group_comparison_stats.csv<br/>compositional_clr_stats.csv, edger_*")]
  o9[("09_exports<br/>catalyst/, cycondor/, spectre/, flowjo/<br/>*.gatingml.xml")]
  o10[("10_filtered_fcs<br/>one FCS file per sample")]
  o11[("11_explore<br/>and explore_report.html")]
  o12[("12_by_timepoint")]
  top[("top of results/<br/>report.html<br/>.rds, .gz, .uwot files")]
  class o0,o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12,top out

  READ --> o1
  PEACO -.-> o1
  GATE --> o2
  UNC --> o2
  QC --> o3
  SCORE --> o4
  CLIN --> o5
  EMBED --> o6
  CLUST -.-> o6
  COUNTS --> o7
  STATS --> o8
  EXP -.-> o9
  FILT --> o10
  EXPL -.-> o11
  TP -.-> o12
  REP --> o0
  REP --> top
```

Each step and the reasons for its methods are described in
[About](https://bhagesh-h.github.io/cyRAVEN/articles/about.html). Every output
file is listed in
[Advanced](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.html).
