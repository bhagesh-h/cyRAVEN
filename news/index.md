# Changelog

## cyRAVEN 0.99.0

First version prepared for Bioconductor, which asks for the number
0.99.0. The same code was numbered 1.0.0 until December 2026. A copy of
a container image tagged `1.0.0` is older than 0.99.0, although the
number is higher.

This page lists what the package does and the latest changes. The
complete list of earlier changes is in the git history of this file.

### Overview of the features

- **Input**: conventional and spectral FCS files, and bead-normalised
  mass cytometry files with `--platform mass`. Samples are described in
  one CSV file and populations in one YAML file. `--check` tests both
  before a run, and `--write-samples` and `--write-template` write a
  first version of each.
- **Gating**: scatter, singlet, viability and CD45 gates, then one cut
  per marker and sample at the minimum of the density. FMO controls can
  check or set a cut. Cuts can also lie along the diagonal of two
  markers (`pair:`) or on the contour of a two-marker mixture
  (`contour:`).
- **Quality control**: saturated events, signal over acquisition time,
  compensation status, residual spillover, spillover spreading,
  autofluorescence, unmixing residuals and drift of markers between
  batches.
- **Uncertainty**: each frequency has a standard uncertainty from the
  position of its cuts and one from the number of events, with limits of
  detection and quantification.
- **Statistics**: tests between groups with one value per donor, paired
  and repeated-measures designs, compositional tests, edgeR and mixed
  models (optional), marker intensity per population, and clinical
  variables.
- **Embedding and clustering**: UMAP and FlowSOM, a mode without
  declared populations (`--explore`), gating strategies for clusters
  (`--explain-clusters`) and batch correction that is refused when batch
  and group coincide.
- **Output**: `report.html`, figures, tables, filtered FCS files,
  Gating-ML, and exports for FlowJo, CATALYST, Spectre and cyCONDOR.

### Use from R

- [`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)
  takes the data as its first argument, as a folder, file names or a
  `flowSet`, and the options by name:
  `run_cyraven("data/fcs", samples = "samples.csv", config = "analysis.yaml")`.
  The sample sheet can be a data frame and the config a list. A list of
  options still works, and so does the command line. A misspelled option
  stops the call.
- It returns a `SummarizedExperiment` with the counts, the percentages
  and their uncertainty per population and sample.
  [`read_results()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_results.md)
  reads the same object from the results folder of an earlier run.
- A call from R without `outdir` writes to a temporary folder instead of
  `results/`, and uses two threads instead of all cores. The command
  line keeps its defaults. The results do not depend on the number of
  threads.
- optparse, S4Vectors and SummarizedExperiment are now required
  packages.
- The README, the website and the articles describe the use in R first.

### Old files are removed on Windows too

- A run into the folder of an earlier run removes the files that it does
  not write again. On Windows it kept them, because the paths were
  compared with different separators.

### The acquisition check no longer calls stable files unstable

- **What was wrong.** The check compared the median of each marker over
  time. For a marker carried by about half of the events the median lies
  between the two peaks and jumps from one to the other when the share
  changes by one per cent. In simulated stable files with one such
  marker, up to 97% of files of 40,000 events were flagged.
- **What it does now.** It follows the mean rank of the values, which
  changes in proportion to the share. The limit (`--acquisition-mad-k`)
  is unchanged. No published method relies on the median alone: flowCut
  uses the mean first (Meskas et al. 2023,
  [doi:10.1002/cyto.a.24670](https://doi.org/10.1002/cyto.a.24670)),
  flowAI the mean and variance (Monaco et al. 2016,
  [doi:10.1093/bioinformatics/btw191](https://doi.org/10.1093/bioinformatics/btw191)),
  PeacoQC the position of each peak (Emmaneel et al. 2022,
  [doi:10.1002/cyto.a.24501](https://doi.org/10.1002/cyto.a.24501)).
- **Test on 81 public files.** With the event times shuffled, so that
  every file is stable, the old check flagged 16 files and the new one
  none. With a signal 50% higher in a tenth of the measurement, the old
  check found it in 79 files and the new one in 77.
- `acquisition_qc.csv` changes, and so do results of runs with
  `--drop-unstable-events`. Other runs keep their results.

### Smaller changes

- Every help page says what the function returns.
- Functions with a `seed` argument give the random stream of the R
  session back when they end, and so does
  [`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md).
  The exception is
  [`run_umap()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_umap.md):
  uwot sets the seed itself. The numbers drawn are the same as before.
- withr is now a required package. It was already installed with
  ggplot2.

### Examples and a worked example

- Every exported function has an example that runs.
- [`simulate_cohort()`](https://bhagesh-h.github.io/cyRAVEN/reference/simulate_cohort.md)
  writes a small simulated study with known differences between its
  groups;
  [`example_cohort()`](https://bhagesh-h.github.io/cyRAVEN/reference/simulate_cohort.md)
  also gates it. The examples use them. The data show how the functions
  are used, not how well they work on real samples.
- New article **A worked example**, whose code is run when it is built.
  The options reference, *Inputs and options*, moved to
  `articles/options.html`.
- The comparison with other packages is corrected: openCyto and
  flowDensity also set gates from the data of each sample.
- [`fig_group_volcano()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_group_volcano.md)
  no longer warns about an unknown parameter, and the uncertainty figure
  no longer uses a function that ggplot2 4.0.0 deprecates.

### A spillover matrix from single stains (optional)

- **`--compute-spillover`**, with `--single-stains`, computes the
  spillover matrix from single-stain controls and uses it for every
  file. It is off by default, and for conventional flow cytometry only:
  spectral, unmixed, already compensated and mass cytometry files are
  refused.
- Each coefficient is the slope of a robust regression on the main
  scatter population, the first step of AutoSpill (Roca et al. 2021,
  [doi:10.1038/s41467-021-23126-8](https://doi.org/10.1038/s41467-021-23126-8)).
- A control is used only when three ways of estimating its coefficients
  agree within 0.05 and at least 95% of its variation on its own
  detector is signal. If a stained detector has no such control the run
  stops, names the control and writes the matrix as unconfirmed.
- On 39 controls from two public conventional data sets the 38 accepted
  ones were within 0.031 of the FACSDiva matrix (median difference
  0.0001 to 0.0003). The other one was too dim. On a set of cell
  controls kept apart until the method was final, 4 of 6 were accepted,
  within 0.009. The two refused ones were within 0.024, so the check
  refuses some usable controls, mostly on cells.

### Raw files of a Sony ID7000

- Every detector is read. Their labels (`355nm : CH1 - Area`) name the
  laser and the detector, but were read as marker and dye, so all
  detectors of a laser got the same name and all but the first were
  dropped without a message. The channel name (`355CH1-A`) is used now.
  Unmixed files are read as before. On two public data sets 147
  detectors are read per file. In the one where both versions were run,
  the earlier version read 5.

### Clinical variables that change between visits

- **They are tested within patients.** A severity score recorded at each
  visit was tested as if every visit were another person, with a flag
  beside it. With no true association, 14 to 27% of simulated tests gave
  p \< 0.05 (12 patients with 3 visits, 8 with 6). The visits of a
  patient are now compared with each other (repeated-measures
  correlation on ranks), which gives 4 to 6%, and finds a true change
  within patients more often. `clinical_association.csv` names the test.
  Variables that are constant within a patient, and studies with one
  sample per patient, get the same results as before.

### Repeated samples of a donor, and cuts without a density minimum

- **Between-group tests use one value per donor.** With a `patient_id`
  that has several samples in one group, each sample was tested as if it
  came from another person. With three donors per group and seven visits
  each, and half to four fifths of the variance between donors, 34 to
  45% of simulated tests without a true difference gave p \< 0.05. The
  median of a donor’s samples is now tested, in every between-group test
  and in `--explore`; event counts are summed for edgeR.
  `group_comparison_stats.csv` and the tables like it have
  `n_samples_reference` and `n_samples_comparison`, and
  `design_feasibility.csv` says where it applied. Studies with one
  sample per donor and group get the same results as before.
- `population_frequencies.csv` has `cut_above_positive_peak`: cuts
  without a density minimum above a main peak that is probably stained
  cells. The log warns, and `thresholds_used.csv` has the values behind
  it (`main_peak`, `main_peak_sd`). No cut is moved.
- `cuts_without_minimum` also names a within-parent cut that was taken
  over from all cells and leaves almost the whole parent on one side.
- `group_comparison_stats.csv` counts the samples per group whose cut
  had no density minimum (`no_minimum_reference`,
  `no_minimum_comparison`).
- The log prints the `--cofactor` to pass when only some samples are
  rerun.

### Results folder in step folders

- Each output file is now in `<outdir>/<step>/<format>/`, for example
  `02_gating/csv/thresholds_used.csv` or
  `04_populations/png/population_frequencies.png`. The steps are
  `00_run` to `12_by_timepoint`; the Advanced article lists them.
  `report.html`, `explore_report.html` and the `.rds`, `.gz`, `.uwot`
  and `.RData` files stay at the top. A run used to write some 180 files
  side by side.
- The folders for CATALYST, Spectre, cyCONDOR and FlowJo keep their
  inner layout, under `09_exports/`, since those programs read them as
  they are.
- `explore_report.html` is now beside `report.html` instead of in
  `explore/`.
- Each file is written into its folder as the run makes it, so the
  folders fill while the run goes. The report finds the files in the new
  folders, and results folders from earlier versions are still read.

### Corrections found by running open data sets

Each change below fixes a wrong result seen on published data, and was
checked by running that data again.

#### Reading and quality control

- Events saturated only in a scatter channel are kept; their
  fluorescence is on scale. Removing them had removed most large and
  granular cells (lung macrophages, megakaryocytes).
  `margin_composition.csv` shows which cells the removed events were.
- A declared channel range below the data no longer removes the bright
  cells above it.
- Channel names of the first CyTOF software (`Ir(190.960)-Dual`) are
  read.
- A cofactor at the edge of its search range is named in the log. A
  cofactor counts as at the edge within 0.1% of it; on the open data the
  values at a bound were exact and a real one lay 1.01% from it.

#### Gates before the populations

- The FSC-A cut is made only where the events below it are debris. With
  CD45, that is decided from CD45; without it, from the lineage markers.
  Files already gated to cells keep their cells.
- The live gate takes the first minimum above the live cells, and uses a
  declared viability FMO. Fixable amine dyes are recognised by more
  names. On mass cytometry without a viability dye, the log names the
  unlabelled 103Rh and 194-198Pt channels, the metals of viability
  stains.
- A CD45 cut above the main group of live cells moves to the minimum
  below it (thymus, gut).
- On mass cytometry, live CD66b+ events stay in the CD45+ parent even
  below the CD45 cut, as in the Maxpar Direct Immune Profiling Assay
  gating, where granulocytes are CD45lo CD66b+. On whole blood with CD45
  on 89Y, the cut at the background had removed 18-21% of live cells,
  nearly all neutrophils, in three of 50 files.
- The live-share check compares a sample with the samples of the same
  panel and tissue, so tissues with different viability are not flagged
  against each other.

#### Cuts

- FMO matrices are kept until every sample’s cuts are set; before, every
  FMO after the first sample was refused.
- An FMO cut stays at its 99.5th percentile unless the FMO holds a
  separate positive population.
- On ion counts, a mostly positive marker with no minimum is cut at 10
  counts, and `pair:` and `contour:` channels are cut as on
  fluorescence.
- A lineage marker with two minima keeps the lower one only if the cells
  the configuration excludes lie above it less often. A weak bright
  population gets a minimum instead of a tail gate.
- On ion counts, a cut with no minimum can be raised to the 99.5th
  percentile of the cells the configuration excludes, unless that would
  cut into the positive cells.
- Within a parent, a cut with no minimum falls back to the CD45+ cut
  where that one is a minimum. With `--peer-cuts`, the median of the
  minima the other samples of the same tissue found is used
  (`--tissue-column`), or of the panel’s samples where the tissue has
  too few minima.
- `--peer-cuts` takes a sample’s peers from the samples of the same
  tissue (`--tissue-column`), across groups and conditions, and from the
  whole panel where the tissue has too few samples to set the cut.
- New sample-sheet column `background_sample`: cytokine cuts are set on
  the unstimulated well of the same donor, and the frequency is reported
  with the background subtracted.

#### Checks and reports

- `population_frequencies.csv` names the cuts with no minimum behind
  each population, cuts on channels that receive spreading, overlapping
  populations and cuts that resampling does not reproduce.
- New `lineage_conflicts.csv`: events above the cuts of two lineages the
  configuration keeps apart.
- A marker that a population needs and that has fewer than 20 events
  above its cut (`--lod-events`) in every sample is named.
- The log notes about populations “in most samples” count study samples,
  not controls.
- The scale-outlier check needs four peers, names cuts that fall into
  two groups, and names the populations that use each cut.
- The cluster check judges a population together with the populations
  nested in it, and says when the clustering did not use the marker that
  defines it.
- Batch drift of a marker at background is not called a difference on
  ion counts.
- A rerun into the same folder removes the files the previous run wrote
  and this one did not (`run_outputs.txt`).
- Forked steps use fewer workers when memory would not hold them, figure
  pages included. The counts and percentages are written as
  `gate_counts.partial.csv` and `population_frequencies.partial.csv`
  before the first forked step, so a run killed at its memory limit
  still leaves them; a finished run replaces them with the full tables.
- Gate proposals for a large cluster no longer fail: the recall rescale
  multiplied two integer counts, which overflowed above about 2 billion
  (a cluster of 123,322 cells got “no gate could be fitted”).
- Each limit added here names, in the code, the publication or the open
  data it comes from. The ICS background rule cited Maecker and
  others (2005) for setting the gate on the unstimulated well; the paper
  subtracts that well’s frequency and reports backgrounds of 0.1% or
  lower, and the text now says so.

### Fixed: a run on part of a cohort

- `--total-counts`: a yield labelled with a timepoint now matches only
  an acquisition at that timepoint. A donor with one acquisition in the
  run used to take every timepoint’s yield from the counts file, which
  stopped the step with “received more than one total”, or, with one
  dated yield, gave the acquisition a count from another draw.
- `--edger-nested` no longer stops with “subscript out of bounds” when
  the panel declares a `parent:` and `--other` is set. Other CD45+ is
  counted against the CD45+ count, as every population without a
  declared parent is.

### Filtered FCS files are written by default

- Every run now writes the cells its results are based on as FCS files,
  one per sample, in `filtered_fcs/06_cd45/`, with
  `filtered_fcs_index.csv` and `event_filter.csv.gz`. Values are those
  of the original file.
  - `--export-filtered-fcs all` writes every step and each population,
    as before.
  - `--export-filtered-fcs none` writes no files.
- With `--recursive`, FCS files that an earlier run wrote inside the
  data folder are skipped instead of read as further samples. The log
  names the folders.
- A second run into the same results folder first removes the filtered
  files of the first, so that a folder never mixes the samples of two
  runs. With `none`, existing files are left in place.

### Compensation or unmixing, and what every column means

- The report and the figures now say “unmixing” for spectral data and
  “compensation” for data corrected with a spillover matrix. Runs with
  both, or without this information, say “compensation or unmixing”.
  Before, spectral data were described with the words for conventional
  data.

- `compensation_status.csv` has a new column `method`, taken from the
  instrument name and the file’s matrix.

- Results that apply to both use neutral words:

  | Before | Now |
  |----|----|
  | `over-compensated` | `too much subtracted` |
  | `possible under-compensation or co-expression` | `too little subtracted, or co-expression` |
  | `cell type, not compensation` | `cell type, not an error` |
  | `check unmixing: ...` | `check: too much subtracted in several pairs`, and so on |
  | column `n_over_compensated` | `n_over_subtracted` |
  | column `possible_compensation_error` | `possible_subtraction_error` |

  The numbers behind them are unchanged.

- Each table in the reports has a list “What the columns mean”. The same
  text appears when the mouse is over a column heading, and the search
  finds it.

### Fixed: markers that most of a population carries

- A marker read inside a population is cut on that population’s own
  cells. Where nearly all of them were positive there was no gap, and
  the cut was placed above the positive peak: CD127 on CD4 T cells,
  HLA-DR on B cells and CD45RA on NK cells came out near 0% positive.
  When no gap is found and the population’s median lies above the CD45+
  cut, the CD45+ cut is now used. `cut_scope` says so.
  - This changes `pct_positive` in `functional_markers.csv` and
    `population_marker_mfi.csv`, the tests that read them and the dot
    plot. Cuts that define populations, and all frequencies, are
    unchanged.

### Mass cytometry

- **`--platform mass`** runs bead-normalised CyTOF files. Beads are
  removed by 140Ce, debris by the DNA intercalator, and doublets by DNA,
  event length and the Gaussian parameters. The arcsinh cofactor is 5.
  - `mass_events.csv` and `mass_cuts.csv` hold the counts and every cut.
  - Gating-ML, filtered FCS, the single-cell exports, `--check` and
    `--list-channels` work as for fluorescence.
  - **`mass_spillover_positive.csv`** counts the positive cells that
    spillover between metals could explain at most, and names the
    source. Only pairs one mass apart, 16 apart or of one element are
    considered.
  - `--spillover` takes a matrix measured on single-stained beads and
    corrects the counts by non-negative least squares.
  - Options that describe fluorescence stop the run. So does a mass
    cytometry file without `--platform mass`.
- Gating was tested on three public datasets:
  - Bone marrow of two donors with published manual labels (Levine and
    others, 2015, 32 markers). F1 was 0.997 and 0.998 for CD4 and for
    CD8 T cells, 0.98 and 0.99 for B cells, 0.99 and 1.00 for NK cells,
    0.94 and 0.99 for progenitors, 0.90 and 0.99 for plasmacytoid
    dendritic cells, 0.92 and 0.95 for basophils, and 0.79 and 0.85 for
    monocytes, whose CD14 is dim. The definitions use the markers that
    separated in this dataset.
  - Whole blood (Capelle and others, 2023), one million events. The DNA
    cut and the pulse parameters lowered the share of CD14+ cells that
    also carry CD3 from 13.4% to 4.2%.
  - Whole blood, four files (Figshare 25351981): beads were 1.6 to 4.4%
    of the events, with a drift of at most 1.05.
- Spillover was tested on single-stained beads and PBMC of one
  experiment (Chevrier and others, 2018):
  - The limit held 341 of 342 shares measured on the beads, and the last
    within 0.0002. For all 66 marker and sample pairs it was at least
    the effect of the measured matrix. The two ranked the markers alike
    (Spearman 0.92).
  - In one sample CD16 on 167Er leaked into CD14 on 168Er. CD14+CD3-
    cells were 34.9% without and 9.5% with the matrix. The cells that
    lost CD14 were bright for CD16 and had no CD36, CD64 or HLA-DR.
    Without the matrix the screen had named CD16 as the source of up to
    53% of the CD14+ cells.
  - The correction equals CATALYST’s within 1e-06 counts.

### Manual gates compared cell by cell

- **`--manual-membership`** compares each cell’s manual gate with
  cyRAVEN’s and writes precision, recall and F1 per sample and
  population to `manual_agreement_events.csv`. `first_divergent_gate`
  names the gate at which the two part, so a singlet gate is not
  mistaken for a wrong CD4 cut.
- `manual_from_flowjo.sh` reads the gates from a FlowJo workspace with
  GateLab (MIT licence) in a container. A gate whose count differs from
  FlowJo’s by more than 0.5% of the parent is not compared.
- Tested on three public PBMC files with a FlowJo workspace (FlowKit,
  BSD licence):
  - GateLab’s counts were within 0.1% of the parent of FlowJo’s in all
    42 gates.
  - Within the same parent, F1 was above 0.99 for T cells, 0.99 for CD4
    and 0.96 to 0.97 for CD8 T cells.
  - Over all events it was 0.56 to 0.65 for the same cells. The table
    named the reason, a scatter gate that had removed 60% of the events.
  - CD107a agreed badly (F1 at most 0.57 within the parent): the derived
    cut lies below the manual one.

### Batch correction learned from anchor samples

- **`anchor` and `anchor_set`** columns in the sample sheet mark one
  donor’s cells stained and measured again in every batch. Anchors are
  gated and embedded and stay out of every statistic.
- **`--batch-method anchor`** learns one map per batch and marker from
  the anchors. No study sample enters the fit, so it also runs when
  batch and group coincide. As before, only the embedding and the
  clustering use corrected values.
  - `anchor_qc.csv` gives the distance between batches before and after.
    A second donor set, kept out of the fit, tests the maps.
  - `anchor_frequencies.csv` gives the technical error of each
    population.
  - A batch without an anchor stops the correction for every batch.
- Tested on public spectral data with four controls in each of 18
  batches (Zenodo 15388817, 25 markers). The distance is the mean Earth
  Mover’s distance between batches.
  - In 12 batches the two controls of a kind look like tubes of the same
    cells (distance below 0.2 within the batch). Maps learned on one
    tube brought the other 71 to 77% closer, for every marker.
  - In the other 6 batches the two controls differ. The maps still
    brought the second control 34 to 42% closer, for 14 to 20 of the 25
    markers.
  - Maps from resting cells brought stimulated cells 10 to 25% closer
    and moved 5 to 13 markers further apart. Maps from stimulated cells
    did nothing useful for resting cells. Anchors have to be treated
    like the samples.
  - With batch and group fully overlapping, the mean error of a group
    difference fell from 0.178 to 0.102 (arcsinh units, 6 batches, all
    20 splits better) with an anchor that differed from both groups.

### Fixed: batch correction did not see the study group

- With `--samples` or `--patient-table` the group column is part of the
  patient data, and `--correct-batch` looked only at the sample map.
  Cramér’s *V* was reported as “not assessed” and a design with batch
  and group overlapping was corrected instead of refused. The same
  happened when `--group-column` was left at its default.
- Only runs with `--correct-batch` are affected, and only their
  embedding and clustering. If `batch_correction.csv` says “V = not
  assessed”, run again.

### Scatter gate on files without debris

- **`--auto-fix-gates`** now also skips a scatter gate that found no
  minimum in FSC-A. The fallback, the 60th percentile, removes 60% of
  the events whatever they are, which is wrong for files cleaned of
  debris before. On the three files above F1 over all events rose from
  0.61 to 0.96-0.98 for T cells. Without the option nothing changes, and
  the log warns as before.
- Where CD45 was measured, the cut stays if the events below it carry
  none, since those are debris. Fewer than one in eight of them then
  reach the median CD45 of the events above. It was one in twenty in a
  file with debris, and at least one in five in 15 public files gated to
  CD45+ cells before.
- `--list-channels` and `--check` name a channel without a marker name
  as the run does (`CD3.APC.H7.A`). They used to print the spelling of
  the file, which the run did not find.

### Unmixing checked against the raw files

- **`--raw-files <directory>`** pairs each unmixed spectral file with
  its raw file, recovers the matrix that was used, and reports the
  signal it left unexplained: per sample in `unmixing_residual.csv`, per
  dye in `unmixing_residual_dyes.csv` and `unmixing_residual.png`.
  - Files are paired by their events, not by name.
  - Weighted unmixing and autofluorescence chosen per cell are refused,
    because no single matrix exists.
  - A dye with too little signal is marked as not readable.
- Tested on 23 public Cytek Aurora pairs from two studies (Zenodo
  22783306, Mendeley ch5dnspd79):
  - Every raw file was found, also among three samples with the same
    number of events. One matrix returned the unmixed values within
    6e-06.
  - In three samples of one study the same misfit appeared in each: 9.6%
    of the reference spectrum for Alexa Fluor 700 and 6.7% for FITC.
    Their references were beads.
  - The same samples unmixed with AutoSpectral were refused, as
    intended.

### Positive cells that spreading could explain

- **`spread_positive_check.csv`**, written with `--single-stains`,
  counts the positive cells that lie above the cut by less than twice
  the spreading they receive from the other dyes. No cell is removed.
- Tested on a public FMO (Zenodo 22783306, CD34 PE left out), where
  every positive cell is false:
  - The width predicted from the single stains followed the width
    measured in the FMO over nine of ten spreading levels.
  - At three cuts the check named 78 to 81% of the FMO’s positive cells,
    and 23 to 53% of those in the stained samples.
  - For Zombie Aqua the prediction did not hold: that channel also fell
    as other dyes rose, which is a misfit and not spreading.

### Expected spreading from reference spectra

- `panel_spectral_complexity.csv` gives, for spectral panels,
  AutoSpectral’s cosine similarity and hotspot of each pair of
  fluorochromes and the complexity index of the panel. The spectra are
  read from `--reference-spectra` or an installed AutoSpectral and are
  not part of the package.
- On a 26-colour ID7000 panel the values equal those of AutoSpectral
  1.9.0. 20 of the 26 fluorochromes have a spectrum in its library. The
  other six are listed in `panel_unmatched_fluorochromes.csv`.
- On the files of that panel the expected spreading agreed only weakly
  with the measured one (Spearman 0.11 over 304 pairs). It ranks panel
  designs and does not replace the measurement.
