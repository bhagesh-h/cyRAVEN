# How a cyRAVEN run flows

The diagram shows the steps of a run, the tools each step uses, the files it
reads and the results folder it writes to. Each box holds one step and the
folder it writes. Solid arrows are always run.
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
  style IN fill:#f3f7fc,stroke:#3b6ea5
  subgraph B_READ["Read"]
    READ["Read and compensate<br/>flowCore read.FCS<br/>file $SPILLOVER or spillover.csv<br/>remove events at the top of a channel<br/>acquisition-time stability check"]
    o1[("01_input<br/>compensation_status.csv<br/>scatter_core.csv, margin_events.csv<br/>acquisition_qc.csv")]
  end
  style B_READ fill:#fdfdf8,stroke:#999
  subgraph B_PEACO["PeacoQC"]
    PEACO["PeacoQC<br/>--peacoqc"]
  end
  style B_PEACO fill:#fdfdf8,stroke:#999
  subgraph B_TRANS["Transform"]
    TRANS["Transform<br/>arcsinh, cofactor found per run<br/>or flowCore logicle with --transform logicle"]
  end
  style B_TRANS fill:#fdfdf8,stroke:#999
  subgraph B_GATE["Gate"]
    GATE["Gate each sample<br/>scatter, singlets, live, CD45+<br/>a cut per marker: density minimum,<br/>declared control or FMO 99.5th percentile,<br/>tail gate; peer cuts with --peer-cuts<br/>pair and contour gates: flowClust"]
    o2[("02_gating<br/>thresholds_used.csv, gate_adjustments.csv<br/>gating_qc.png, uncertainty_budget.csv")]
  end
  style B_GATE fill:#fdfdf8,stroke:#999
  subgraph B_UNC["Uncertainty"]
    UNC["Uncertainty<br/>each cut re-derived on resampled events"]
  end
  style B_UNC fill:#fdfdf8,stroke:#999
  subgraph B_QC["Checks"]
    QC["Staining and batch checks<br/>failed stains, drift over time,<br/>batch and group overlap"]
    o3[("03_qc<br/>staining_qc.csv<br/>lineage_staining.csv")]
  end
  style B_QC fill:#fdfdf8,stroke:#999
  subgraph B_SCORE["Score"]
    SCORE["Score populations<br/>rules from analysis.yaml<br/>one label per cell"]
    o4[("04_populations<br/>population_frequencies.csv<br/>definition_overlaps.csv")]
  end
  style B_SCORE fill:#fdfdf8,stroke:#999
  subgraph B_CLIN["Patient metadata"]
    CLIN["Patient metadata<br/>clinical associations with --clinical-columns"]
    o5[("05_clinical<br/>patient_metadata, clinical_*")]
  end
  style B_CLIN fill:#fdfdf8,stroke:#999
  subgraph B_EMBED["UMAP and clustering"]
    EMBED["UMAP<br/>uwot, up to the lower-quartile<br/>cell count from each sample"]
    CLUST["Clustering<br/>--cluster: FlowSOM SOM and consensus metaclustering<br/>--explain-clusters: polygon gating strategy per cluster"]
    o6[("06_embedding<br/>cells_umap, umap_*.png<br/>unsupervised_clusters, cluster_gate_agreement")]
  end
  style B_EMBED fill:#fdfdf8,stroke:#999
  subgraph B_COUNTS["Cell counts"]
    COUNTS["Cell counts<br/>readxl for Excel files<br/>cells per microlitre"]
    o7[("07_counts<br/>total_counts, absolute_counts")]
  end
  style B_COUNTS fill:#fdfdf8,stroke:#999
  subgraph B_STATS["Group tests"]
    STATS["Group tests, one value per sample<br/>Wilcoxon or Kruskal-Wallis, Cliff's delta,<br/>Benjamini-Hochberg, centred log-ratios<br/>edgeR, lme4 glmer with repeated samples<br/>limma with --state-test limma"]
    o8[("08_statistics<br/>group_comparison_stats.csv<br/>compositional_clr_stats.csv, edger_*")]
  end
  style B_STATS fill:#fdfdf8,stroke:#999
  subgraph B_EXP["Exports"]
    EXP["Exports<br/>--export-catalyst: SingleCellExperiment<br/>--export-cycondor, --export-spectre<br/>--flowjo-export: flowCore write.FCS<br/>--export-gates: Gating-ML"]
    o9[("09_exports<br/>catalyst/, cycondor/, spectre/, flowjo/<br/>*.gatingml.xml")]
  end
  style B_EXP fill:#fdfdf8,stroke:#999
  subgraph B_FILT["Filtered FCS"]
    FILT["Filtered FCS files<br/>flowCore write.FCS<br/>on by default, CD45+ cells"]
    o10[("10_filtered_fcs<br/>one FCS file per sample")]
  end
  style B_FILT fill:#fdfdf8,stroke:#999
  subgraph B_EXPL["Explore mode"]
    EXPL["Explore mode<br/>--explore: SOM and UMAP on single cells,<br/>without the CD45 gate"]
    o11[("11_explore<br/>and explore_report.html")]
  end
  style B_EXPL fill:#fdfdf8,stroke:#999
  subgraph B_TP["By timepoint"]
    TP["Figures per timepoint<br/>--split-by-timepoint"]
    o12[("12_by_timepoint")]
  end
  style B_TP fill:#fdfdf8,stroke:#999
  subgraph B_REP["Report"]
    REP["Report<br/>ggplot2, patchwork<br/>run manifest, suggested config"]
    o0[("00_run<br/>run_manifest.txt<br/>suggested_config_next_run.yaml")]
    top[("top of results/<br/>report.html<br/>.rds, .gz, .uwot files")]
  end
  style B_REP fill:#fdfdf8,stroke:#999
  class fcs,sheet,cfg,spill,ss,pt,tc input
  class READ,TRANS,GATE,QC,SCORE,UNC,CLIN,EMBED,COUNTS,STATS,FILT,REP step
  class PEACO,CLUST,EXPL,TP,EXP opt
  class o0,o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12,top out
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
