# cyRAVEN 0.99.0

The version number is 0.99.0, which Bioconductor asks of a new package. The same
code was numbered 1.0.0 until December 2026, and container images built before
then keep their `1.0.0` tags. They are older than 0.99.0, although the number is
higher.

## The acquisition check no longer calls stable files unstable

- **What was wrong.** The check compared the median of each marker over time.
  For a marker carried by about half of the events the median lies between the
  two peaks and jumps from one to the other when the share changes by one per
  cent. In simulated stable files with one such marker, up to 97% of files of
  40,000 events were flagged.
- **What it does now.** It follows the mean rank of the values, which changes
  in proportion to the share. The limit (`--acquisition-mad-k`) is unchanged. No published
  method relies on the median alone: flowCut uses the mean first (Meskas et al.
  2023, [doi:10.1002/cyto.a.24670](https://doi.org/10.1002/cyto.a.24670)),
  flowAI the mean and variance (Monaco et al. 2016,
  [doi:10.1093/bioinformatics/btw191](https://doi.org/10.1093/bioinformatics/btw191)),
  PeacoQC the position of each peak (Emmaneel et al. 2022,
  [doi:10.1002/cyto.a.24501](https://doi.org/10.1002/cyto.a.24501)).
- **Test on 81 public files.** With the event times shuffled, so that every file
  is stable, the old check flagged 16 files and the new one none. With a signal
  50% higher in a tenth of the measurement, the old check found it in 79 files
  and the new one in 77.
- `acquisition_qc.csv` changes, and so do results of runs with
  `--drop-unstable-events`. Other runs keep their results.

## Smaller changes

- Every help page says what the function returns.
- Functions with a `seed` argument give the random stream of the R session back
  when they end, and so does `run_cyraven()`. The exception is `run_umap()`:
  uwot sets the seed itself. The numbers drawn are the same as before.
- withr is now a required package. It was already installed with ggplot2.

## Examples and a worked example

- Every exported function has an example that runs.
- `simulate_cohort()` writes a small simulated study with known differences
  between its groups; `example_cohort()` also gates it. The examples use them.
  The data show how the functions are used, not how well they work on real
  samples.
- New article **A worked example**, whose code is run when it is built. The
  options reference, *Inputs and options*, moved to `articles/options.html`.
- The comparison with other packages is corrected: openCyto and flowDensity also
  set gates from the data of each sample.
- `fig_group_volcano()` no longer warns about an unknown parameter.

## A spillover matrix from single stains (optional)

- **`--compute-spillover`**, with `--single-stains`, computes the spillover
  matrix from single-stain controls and uses it for every file. It is off by
  default, and for conventional flow cytometry only: spectral, unmixed, already
  compensated and mass cytometry files are refused.
- Each coefficient is the slope of a robust regression on the main scatter
  population, the first step of AutoSpill (Roca et al. 2021,
  [doi:10.1038/s41467-021-23126-8](https://doi.org/10.1038/s41467-021-23126-8)).
- A control is used only when three ways of estimating its coefficients agree
  within 0.05 and at least 95% of its variation on its own detector is signal.
  If a stained detector has no such control the run stops, names the control and
  writes the matrix as unconfirmed.
- On 39 controls from two public conventional data sets the 38 accepted ones
  were within 0.031 of the FACSDiva matrix (median difference 0.0001 to 0.0003).
  The other one was too dim. On a set of cell controls kept apart until the method was
  final, 4 of 6 were accepted, within 0.009. The two refused ones were within
  0.024, so the check refuses some usable controls, mostly on cells.

## Raw files of a Sony ID7000

- Every detector is read. Their labels (`355nm : CH1 - Area`) name the laser
  and the detector, but were read as marker and dye, so all detectors of a laser
  got the same name and all but the first were dropped without a message. The
  channel name (`355CH1-A`) is used now. Unmixed files are read as before.
  On two public data sets 147 detectors are read per file. In the one where both
  versions were run, the earlier version read 5.

## Clinical variables that change between visits

- **They are tested within patients.** A severity score recorded at each visit
  was tested as if every visit were another person, with a flag beside it. With
  no true association, 14 to 27% of simulated tests gave p < 0.05 (12 patients
  with 3 visits, 8 with 6). The visits of a patient are now compared with each
  other (repeated-measures correlation on ranks), which gives 4 to 6%, and
  finds a true change within patients more often. `clinical_association.csv`
  names the test. Variables that are constant within a patient, and studies
  with one sample per patient, get the same results as before.

## Repeated samples of a donor, and cuts without a density minimum

- **Between-group tests use one value per donor.** With a `patient_id` that has
  several samples in one group, each sample was tested as if it came from
  another person. With three donors per group and seven visits each, and half to
  four fifths of the variance between donors, 34 to 45% of simulated tests
  without a true difference gave p < 0.05. The median of a
  donor's samples is now tested, in every between-group test and in
  `--explore`; event counts are summed for edgeR. `group_comparison_stats.csv`
  and the tables like it have `n_samples_reference` and `n_samples_comparison`,
  and `design_feasibility.csv` says where it applied. Studies with one sample
  per donor and group get the same results as before.
- `population_frequencies.csv` has `cut_above_positive_peak`: cuts without a
  density minimum above a main peak that is probably stained cells. The log
  warns, and `thresholds_used.csv` has the values behind it (`main_peak`,
  `main_peak_sd`). No cut is moved.
- `cuts_without_minimum` also names a within-parent cut that was taken over
  from all cells and leaves almost the whole parent on one side.
- `group_comparison_stats.csv` counts the samples per group whose cut had no
  density minimum (`no_minimum_reference`, `no_minimum_comparison`).
- The log prints the `--cofactor` to pass when only some samples are rerun.
- Corrected in the code comments: the operator uncertainty of Grant et al.
  2021 (a range had been given as the typical value), the pages of Popp et al.
  2025 and an author's initial.

## PDF manual removed

- The documentation is no longer built as one PDF. The website is the
  documentation; the PDF link in the navigation bar and the README is gone,
  and the site build no longer installs LaTeX.

## Text logo in the help

- `cyraven --help` starts with the crow and the name as text, from the
  logo. The version line under it is read from the installed package, so it
  follows the version in DESCRIPTION.

## Results folder in step folders

- Each output file is now in `<outdir>/<step>/<format>/`, for example
  `02_gating/csv/thresholds_used.csv` or `04_populations/png/population_frequencies.png`.
  The steps are `00_run` to `12_by_timepoint`; the Advanced article lists
  them. `report.html`, `explore_report.html` and the `.rds`, `.gz`, `.uwot`
  and `.RData` files stay at the top. A run used to write some 180 files side
  by side.
- The folders for CATALYST, Spectre, cyCONDOR and FlowJo keep their inner
  layout, under `09_exports/`, since those programs read them as they are.
- `explore_report.html` is now beside `report.html` instead of in `explore/`.
- Each file is written into its folder as the run makes it, so the folders
  fill while the run goes. The report finds the files in the new folders, and
  results folders from earlier versions are still read.

## Corrections found by running open data sets

Each change below fixes a wrong result seen on published data, and was checked
by running that data again.

### Reading and quality control

- Events saturated only in a scatter channel are kept; their fluorescence is on
  scale. Removing them had removed most large and granular cells (lung
  macrophages, megakaryocytes). `margin_composition.csv` shows which cells the
  removed events were.
- A declared channel range below the data no longer removes the bright cells
  above it.
- Channel names of the first CyTOF software (`Ir(190.960)-Dual`) are read.
- A cofactor at the edge of its search range is named in the log. A cofactor
  counts as at the edge within 0.1% of it; on the open data the values at a
  bound were exact and a real one lay 1.01% from it.

### Gates before the populations

- The FSC-A cut is made only where the events below it are debris. With CD45,
  that is decided from CD45; without it, from the lineage markers. Files
  already gated to cells keep their cells.
- The live gate takes the first minimum above the live cells, and uses a
  declared viability FMO. Fixable amine dyes are recognised by more names.
  On mass cytometry without a viability dye, the log names the unlabelled
  103Rh and 194-198Pt channels, the metals of viability stains.
- A CD45 cut above the main group of live cells moves to the minimum below it
  (thymus, gut).
- On mass cytometry, live CD66b+ events stay in the CD45+ parent even below
  the CD45 cut, as in the Maxpar Direct Immune Profiling Assay gating, where
  granulocytes are CD45lo CD66b+. On whole blood with CD45 on 89Y, the cut at
  the background had removed 18-21% of live cells, nearly all neutrophils, in
  three of 50 files.
- The live-share check compares a sample with the samples of the same panel
  and tissue, so tissues with different viability are not flagged against
  each other.

### Cuts

- FMO matrices are kept until every sample's cuts are set; before, every FMO
  after the first sample was refused.
- An FMO cut stays at its 99.5th percentile unless the FMO holds a separate
  positive population.
- On ion counts, a mostly positive marker with no minimum is cut at 10 counts,
  and `pair:` and `contour:` channels are cut as on fluorescence.
- A lineage marker with two minima keeps the lower one only if the cells the
  configuration excludes lie above it less often. A weak bright population
  gets a minimum instead of a tail gate.
- On ion counts, a cut with no minimum can be raised to the 99.5th percentile
  of the cells the configuration excludes, unless that would cut into the
  positive cells.
- Within a parent, a cut with no minimum falls back to the CD45+ cut where that
  one is a minimum. With `--peer-cuts`, the median of the minima the other
  samples of the same tissue found is used (`--tissue-column`), or of the
  panel's samples where the tissue has too few minima.
- `--peer-cuts` takes a sample's peers from the samples of the same tissue
  (`--tissue-column`), across groups and conditions, and from the whole panel
  where the tissue has too few samples to set the cut.
- New sample-sheet column `background_sample`: cytokine cuts are set on the
  unstimulated well of the same donor, and the frequency is reported with the
  background subtracted.

### Checks and reports

- `population_frequencies.csv` names the cuts with no minimum behind each
  population, cuts on channels that receive spreading, overlapping populations
  and cuts that resampling does not reproduce.
- New `lineage_conflicts.csv`: events above the cuts of two lineages the
  configuration keeps apart.
- A marker that a population needs and that has fewer than 20 events above
  its cut (`--lod-events`) in every sample is named.
- The log notes about populations "in most samples" count study samples, not
  controls.
- The scale-outlier check needs four peers, names cuts that fall into two
  groups, and names the populations that use each cut.
- The cluster check judges a population together with the populations nested
  in it, and says when the clustering did not use the marker that defines it.
- Batch drift of a marker at background is not called a difference on ion
  counts.
- A rerun into the same folder removes the files the previous run wrote and
  this one did not (`run_outputs.txt`).
- Forked steps use fewer workers when memory would not hold them, figure
  pages included. The counts and percentages are written as
  `gate_counts.partial.csv` and `population_frequencies.partial.csv` before
  the first forked step, so a run killed at its memory limit still leaves
  them; a finished run replaces them with the full tables.
- Gate proposals for a large cluster no longer fail: the recall rescale
  multiplied two integer counts, which overflowed above about 2 billion
  (a cluster of 123,322 cells got "no gate could be fitted").
- Each limit added here names, in the code, the publication or the open data
  it comes from. The ICS background rule cited Maecker and others (2005) for
  setting the gate on the unstimulated well; the paper subtracts that well's
  frequency and reports backgrounds of 0.1% or lower, and the text now says so.

## Fixed: a run on part of a cohort

- `--total-counts`: a yield labelled with a timepoint now matches only an
  acquisition at that timepoint. A donor with one acquisition in the run used to
  take every timepoint's yield from the counts file, which stopped the step with
  "received more than one total", or, with one dated yield, gave the
  acquisition a count from another draw.
- `--edger-nested` no longer stops with "subscript out of bounds" when the
  panel declares a `parent:` and `--other` is set. Other CD45+ is counted
  against the CD45+ count, as every population without a declared parent is.

## Filtered FCS files are written by default

- Every run now writes the cells its results are based on as FCS files, one per
  sample, in `filtered_fcs/06_cd45/`, with `filtered_fcs_index.csv` and
  `event_filter.csv.gz`. Values are those of the original file.
  - `--export-filtered-fcs all` writes every step and each population, as before.
  - `--export-filtered-fcs none` writes no files.
- With `--recursive`, FCS files that an earlier run wrote inside the data folder
  are skipped instead of read as further samples. The log names the folders.
- A second run into the same results folder first removes the filtered files of
  the first, so that a folder never mixes the samples of two runs. With `none`,
  existing files are left in place.

## Plainer text in the reports and figures

- The section texts and file notes of `report.html` and `explore_report.html`,
  and the titles, subtitles and captions of the figures, are rewritten in short
  sentences. Calculations, tables and file names are unchanged.
- The section "Threshold provenance and spillover spreading" is now "Cut
  sources, spillover spreading and compensation" (or "and unmixing" for spectral
  data). It explains each of the three in its own paragraph.
- Three statements were wrong and are corrected:
  - MFI dot plot: the colour is the median of all cells of a population, from
    dark (low) to yellow (high). A small dark dot was described as a few bright
    cells.
  - MFI heatmap by group: darker tiles are dimmer, not brighter.
  - Marker intensity by timepoint: the tiles are the median of the samples, not
    one value per patient.
- `timepoint_marker_intensity.png` no longer cuts off long population names, and
  `group_differences.png` no longer cuts off its subtitle.
- The README, the website and the manual have a new introduction, and the texts of
  the function index are rewritten.
- The gallery figures are redrawn with the new headers, and its text on the MFI
  dot plot is corrected in the same way.

## Compensation or unmixing, and what every column means

- The report and the figures now say "unmixing" for spectral data and
  "compensation" for data corrected with a spillover matrix. Runs with both, or
  without this information, say "compensation or unmixing". Before, spectral data
  were described with the words for conventional data.
- `compensation_status.csv` has a new column `method`, taken from the instrument
  name and the file's matrix.
- Results that apply to both use neutral words:

  | Before | Now |
  |---|---|
  | `over-compensated` | `too much subtracted` |
  | `possible under-compensation or co-expression` | `too little subtracted, or co-expression` |
  | `cell type, not compensation` | `cell type, not an error` |
  | `check unmixing: ...` | `check: too much subtracted in several pairs`, and so on |
  | column `n_over_compensated` | `n_over_subtracted` |
  | column `possible_compensation_error` | `possible_subtraction_error` |

  The numbers behind them are unchanged.
- Each table in the reports has a list "What the columns mean". The same text
  appears when the mouse is over a column heading, and the search finds it.

## Fixed: markers that most of a population carries

- A marker read inside a population is cut on that population's own cells. Where
  nearly all of them were positive there was no gap, and the cut was placed above
  the positive peak: CD127 on CD4 T cells, HLA-DR on B cells and CD45RA on NK
  cells came out near 0% positive. When no gap is found and the population's
  median lies above the CD45+ cut, the CD45+ cut is now used. `cut_scope` says so.
  - This changes `pct_positive` in `functional_markers.csv` and
    `population_marker_mfi.csv`, the tests that read them and the dot plot.
    Cuts that define populations, and all frequencies, are unchanged.

## Gallery on public patient data

- The gallery now shows PBMC of five people living with HIV and five controls
  (27 markers), a batch correction over 18 spectral batches, and an unmixing
  check against raw detector files. All three datasets are public, and the
  article gives the commands and the population definitions.
- `--demo` still writes the small dataset for a first run without a download.
- Figures:
  - `recon_diagnostics.png` leaves out the CD45 row when the panel has no CD45.
  - `umap_populations.png`, `umap_composition.png`, `functional_markers.png` and
    `cohort_composition_heatmap.png` no longer cut off long names and captions.
  - `batch_diagnostic.png` no longer says that no correction is ever applied.

## Singularity and Apptainer

- README, the guide and the Docker Hub page give the Singularity command beside
  the Docker command, and the guide has a table to translate one to the other.
- A container converted from the Docker image now ignores the R libraries and
  start-up files of the user's home folder, as one built from
  `inst/scripts/cyraven.def` already did.

## Title

- The package title is now "Per-Sample Gating and Donor-Level Statistics for Flow
  and Mass Cytometry", in DESCRIPTION, `citation("cyRAVEN")` and CITATION.cff.

## Mass cytometry

- **`--platform mass`** runs bead-normalised CyTOF files. Beads are removed by
  140Ce, debris by the DNA intercalator, and doublets by DNA, event length and
  the Gaussian parameters. The arcsinh cofactor is 5.
  - `mass_events.csv` and `mass_cuts.csv` hold the counts and every cut.
  - Gating-ML, filtered FCS, the single-cell exports, `--check` and
    `--list-channels` work as for fluorescence.
  - **`mass_spillover_positive.csv`** counts the positive cells that spillover
    between metals could explain at most, and names the source. Only pairs one
    mass apart, 16 apart or of one element are considered.
  - `--spillover` takes a matrix measured on single-stained beads and corrects
    the counts by non-negative least squares.
  - Options that describe fluorescence stop the run. So does a mass cytometry
    file without `--platform mass`.
- Gating was tested on three public datasets:
  - Bone marrow of two donors with published manual labels (Levine and others,
    2015, 32 markers). F1 was 0.997 and 0.998 for CD4 and for CD8 T cells, 0.98
    and 0.99 for B cells, 0.99 and 1.00 for NK cells, 0.94 and 0.99 for
    progenitors, 0.90 and 0.99 for plasmacytoid dendritic cells, 0.92 and 0.95
    for basophils, and 0.79 and 0.85 for monocytes, whose CD14 is dim. The
    definitions use the markers that separated in this dataset.
  - Whole blood (Capelle and others, 2023), one million events. The DNA cut
    and the pulse parameters lowered the share of CD14+ cells that also carry
    CD3 from 13.4% to 4.2%.
  - Whole blood, four files (Figshare 25351981): beads were 1.6 to 4.4% of the
    events, with a drift of at most 1.05.
- Spillover was tested on single-stained beads and PBMC of one experiment
  (Chevrier and others, 2018):
  - The limit held 341 of 342 shares measured on the beads, and the last within
    0.0002. For all 66 marker and sample pairs it was at least the effect of the
    measured matrix. The two ranked the markers alike (Spearman 0.92).
  - In one sample CD16 on 167Er leaked into CD14 on 168Er. CD14+CD3- cells were
    34.9% without and 9.5% with the matrix. The cells that lost CD14 were bright
    for CD16 and had no CD36, CD64 or HLA-DR. Without the matrix the screen had
    named CD16 as the source of up to 53% of the CD14+ cells.
  - The correction equals CATALYST's within 1e-06 counts.

## Manual gates compared cell by cell

- **`--manual-membership`** compares each cell's manual gate with cyRAVEN's and
  writes precision, recall and F1 per sample and population to
  `manual_agreement_events.csv`. `first_divergent_gate` names the gate at which
  the two part, so a singlet gate is not mistaken for a wrong CD4 cut.
- `manual_from_flowjo.sh` reads the gates from a FlowJo workspace with GateLab
  (MIT licence) in a container. A gate whose count differs from FlowJo's by more
  than 0.5% of the parent is not compared.
- Tested on three public PBMC files with a FlowJo workspace (FlowKit,
  BSD licence):
  - GateLab's counts were within 0.1% of the parent of FlowJo's in all 42 gates.
  - Within the same parent, F1 was above 0.99 for T cells, 0.99 for CD4 and 0.96
    to 0.97 for CD8 T cells.
  - Over all events it was 0.56 to 0.65 for the same cells. The table named the
    reason, a scatter gate that had removed 60% of the events.
  - CD107a agreed badly (F1 at most 0.57 within the parent): the derived cut lies
    below the manual one.

## Batch correction learned from anchor samples

- **`anchor` and `anchor_set`** columns in the sample sheet mark one donor's
  cells stained and measured again in every batch. Anchors are gated and embedded
  and stay out of every statistic.
- **`--batch-method anchor`** learns one map per batch and marker from the
  anchors. No study sample enters the fit, so it also runs when batch and group
  coincide. As before, only the embedding and the clustering use corrected values.
  - `anchor_qc.csv` gives the distance between batches before and after. A
    second donor set, kept out of the fit, tests the maps.
  - `anchor_frequencies.csv` gives the technical error of each population.
  - A batch without an anchor stops the correction for every batch.
- Tested on public spectral data with four controls in each of 18 batches
  (Zenodo 15388817, 25 markers). The distance is the mean Earth Mover's distance
  between batches.
  - In 12 batches the two controls of a kind look like tubes of the same cells
    (distance below 0.2 within the batch). Maps learned on one tube brought the
    other 71 to 77% closer, for every marker.
  - In the other 6 batches the two controls differ. The maps still brought the
    second control 34 to 42% closer, for 14 to 20 of the 25 markers.
  - Maps from resting cells brought stimulated cells 10 to 25% closer and moved
    5 to 13 markers further apart. Maps from stimulated cells did nothing useful
    for resting cells. Anchors have to be treated like the samples.
  - With batch and group fully overlapping, the mean error of a group difference
    fell from 0.178 to 0.102 (arcsinh units, 6 batches, all 20 splits better)
    with an anchor that differed from both groups.

## Fixed: batch correction did not see the study group

- With `--samples` or `--patient-table` the group column is part of the patient
  data, and `--correct-batch` looked only at the sample map. Cramér's *V* was
  reported as "not assessed" and a design with batch and group overlapping was
  corrected instead of refused. The same happened when `--group-column` was left
  at its default.
- Only runs with `--correct-batch` are affected, and only their embedding and
  clustering. If `batch_correction.csv` says "V = not assessed", run again.

## Scatter gate on files without debris

- **`--auto-fix-gates`** now also skips a scatter gate that found no minimum in
  FSC-A. The fallback, the 60th percentile, removes 60% of the events whatever
  they are, which is wrong for files cleaned of debris before. On the three files
  above F1 over all events rose from 0.61 to 0.96-0.98 for T cells. Without the option
  nothing changes, and the log warns as before.
- Where CD45 was measured, the cut stays if the events below it carry none, since
  those are debris. Fewer than one in eight of them then reach the median CD45 of
  the events above. It was one in twenty in a file with debris, and at least one
  in five in 15 public files gated to CD45+ cells before.
- `--list-channels` and `--check` name a channel without a marker name as the run
  does (`CD3.APC.H7.A`). They used to print the spelling of the file, which the
  run did not find.

## Unmixing checked against the raw files

- **`--raw-files <directory>`** pairs each unmixed spectral file with its raw
  file, recovers the matrix that was used, and reports the signal it left
  unexplained: per sample in `unmixing_residual.csv`, per dye in
  `unmixing_residual_dyes.csv` and `unmixing_residual.png`.
  - Files are paired by their events, not by name.
  - Weighted unmixing and autofluorescence chosen per cell are refused, because
    no single matrix exists.
  - A dye with too little signal is marked as not readable.
- Tested on 23 public Cytek Aurora pairs from two studies (Zenodo 22783306,
  Mendeley ch5dnspd79):
  - Every raw file was found, also among three samples with the same number of
    events. One matrix returned the unmixed values within 6e-06.
  - In three samples of one study the same misfit appeared in each: 9.6% of the
    reference spectrum for Alexa Fluor 700 and 6.7% for FITC. Their references
    were beads.
  - The same samples unmixed with AutoSpectral were refused, as intended.

## Positive cells that spreading could explain

- **`spread_positive_check.csv`**, written with `--single-stains`, counts the
  positive cells that lie above the cut by less than twice the spreading they
  receive from the other dyes. No cell is removed.
- Tested on a public FMO (Zenodo 22783306, CD34 PE left out), where every
  positive cell is false:
  - The width predicted from the single stains followed the width measured in the
    FMO over nine of ten spreading levels.
  - At three cuts the check named 78 to 81% of the FMO's positive cells, and 23
    to 53% of those in the stained samples.
  - For Zombie Aqua the prediction did not hold: that channel also fell as other
    dyes rose, which is a misfit and not spreading.

## Containers

- **Singularity and Apptainer**: `inst/scripts/cyraven.def` builds the container
  from scratch, with the package versions of the Docker image. R packages in your
  home are not loaded.
- **The Docker image is smaller**: 513 MB unpacked, 715 MB before. pandoc is no
  longer in it, because no run uses it. `--build-arg WITH_PANDOC=1` adds it.
- The reference spectra in the images are used without `--reference-spectra`.
  Runs on spectral files then also write `panel_spectral_complexity.csv`, and
  `spreading_pairs.csv` gains the column `expected_hotspot`.

## Documentation site

- The pages use the full width, with links, licence, citation and authors on
  the right. The logo has one size on every page, and no web fonts are loaded.

## Extracted autofluorescence as quality control

- **Autofluorescence channels are set aside without `--ignore-channels`.**
  Spectral unmixing can write the autofluorescence it extracted as channels
  (`AF color 1`, `AF`). They were taken for markers, and files with different
  numbers of them became separate panels. A run on such files that did not name
  them in `--ignore-channels` can therefore change: fewer panels, and cofactors
  and cuts shared by more files. A configuration that names one of these
  channels still gets it as a marker.
  - On a spectral PBMC cohort, the previous version without
    `--ignore-channels` split the files into five panels. Against the correctly
    configured run, 72 of 456 population frequencies differed by more than 1
    percentage point, and the largest difference was 15.9. This version gives
    the configured run's cuts and frequencies without the option.
  - `AF-A` is recognised in files that carry no marker names. `AF 700-A` and
    `AF-647-A`, with a wavelength, are Alexa Fluor stains and stay markers.
- `autofluorescence_qc.csv` gives each channel's median and 95th percentile per
  sample, in all CD45+ cells and in each population.
- `autofluorescence_spill.csv` names the markers that rise or fall with
  autofluorescence, with the rule used between two markers in
  `residual_spillover_pairs.csv`. A marker that falls points to autofluorescence
  subtracted in excess. One that rises may also be expressed by the cells that
  have most autofluorescence, such as monocytes.
- AutoSpectral's `AF Index`, the number of the spectrum chosen for a cell, is
  counted per sample and population in `autofluorescence_index.csv`.
- No value is corrected and no sample is left out.
- On a spectral PBMC cohort, 26 samples carried such channels. No marker
  shifted with a channel that more than one sample has. One sample carried a
  further channel, and 14 of its markers shifted with that one.
- The manual describes unmixing with AutoSpectral before cyRAVEN. The code was
  run on three public Cytek Aurora samples with their controls.
- `compensation_status.csv` calls files with AutoSpectral's keyword
  `UNMIXINGMETHOD` `declared unmixed`. SpectroFlo's placeholder matrix, whose
  only coefficient is 1e-06, no longer counts as an applied one.
- **A run in which no population can be scored stops with the reason** and the
  files' channel names. It used to stop with `invalid 'y' type in 'x && y'`.
  Files that name their dyes and not their markers cause it.

## Output for cyCONDOR

- **`--export-cycondor`** writes the CD45+ cells of each panel as the object
  cyCONDOR works on, `cycondor/<panel>/cyraven_fcd.rds`, with the run's
  transformed values, sample variables, gated labels and UMAP. `as_fcd()` builds
  it. No new package is needed.
  - The labels are in the clustering slot `cyRAVEN`, column `metaclusters`.
  - The UMAP has its own slot when every cell was embedded. Otherwise its
    coordinates are columns of `cell_anno`, because cyCONDOR needs one row per
    cell in every table.
- Tested with cyCONDOR 0.3.0 on a conventional whole-blood cohort (86,119 cells)
  and a spectral PBMC cohort (1,240,898 cells):
  - `check_IDs()` found the same cells in every table. Every label equalled the
    run's own per-cell files, for all cells of the first cohort and the 199,980
    embedded cells of the second.
  - Heatmap, bar, box, dot and confusion plots, `subset_fcd()`,
    `filter_fcd()`, `runPCA()`, `harmonize_PCA()`, `runUMAP()`, `runFlowSOM()`,
    `runPhenograph()`, `runDM()`, `train_transfer_model()` and
    `prepInputDiffcyt()` ran on both. Some ran on a sample of 5,000 cells.
  - `frequency_kruskal_test()` and a diffcyt abundance test ran on the first,
    which has groups.

## A second opinion on supplied labels

- **`--external-labels` also writes `label_disagreement.csv`**: per label, the
  share of cells that a model trained on the other donors' cells calls something
  else with a probability above 0.8. The model is a k-nearest-neighbour
  classifier on all markers. It labels nothing in the results.
  - Read it per label and per donor: which label it was mistaken for, in which
    donor, with sensitivity and positive predictive value. Overall accuracy is
    not given, because it says nothing about a rare population.
  - `label_disagreement_donors.csv` has one row per donor and label. A donor
    whose positive predictive value for a label falls below the other donors'
    has cells that look like that label but are called something else.
  - Donors are whole persons where the sample map has a `patient_id`. The gate
    test in `gate_transferability.csv` now leaves out whole persons too.
- **cyRAVEN's own labels can be checked this way.** Write them with
  `--export-cell-labels` and pass `cell_labels.csv.gz` to `--external-labels`.
- On a conventional whole-blood cohort checked against its own labels, the main
  lineages disagreed in under 0.3% of cells. NK cells disagreed in 17% and
  dendritic cells in 11%.
- Tested there by moving the cut of B cells, CD4 T cells or CD8 T cells in one
  sample at a time (21 or 22 samples), so that 10, 25 or 50% of the population
  lost its label. Between 91% and 99.5% of the cells that lost it were counted
  as disagreeing. At 50% the changed sample always had the lowest positive
  predictive value of all. At 10 and 25% that held for CD4 T cells, but in only
  5 to 29% of the samples for B and CD8 T cells.
- FNN is now imported. uwot already installs it.

## Fixed: drift over time without study groups

- **`drift_over_time.csv` and its figure were missing from runs without
  groups** when no sample lay outside the reference dates. The log said
  "drift over time failed". Both are now written.

## Output for CATALYST, diffcyt and Spectre

- **`--export-catalyst`** writes the CD45+ cells of each panel under
  `catalyst/`: compensated FCS files with `panel.csv` and `md.csv` for
  `CATALYST::prepData()`, and `cyraven_sce.rds`, a `SingleCellExperiment` with
  the run's transformed values, labels and UMAP. `as_sce()` builds the object.
  - The gated labels are the clustering `"population"`.
  - A marker has class `type` when a declared population is defined by it and
    `state` when only a functional block names it.
- **`--export-spectre`** writes one CSV per sample and a sample table under
  `spectre/`, in the column naming Spectre uses.
- Tested with CATALYST 1.30.2, diffcyt and Spectre's `read.files()` on a
  conventional whole-blood cohort (86,119 cells) and a spectral PBMC cohort
  (1,240,898 cells):
  - `prepData()` read the files to the values of `cyraven_sce.rds`, within the
    precision of FCS files.
  - `plotExprHeatmap()`, `plotAbundances()`, `plotCounts()`, `pbMDS()`,
    `plotDR()`, `plotPbExprs()`, `cluster()` and `sce2fcs()` ran on both. A
    diffcyt abundance test ran on the first, which has groups.
  - The 0/1 population columns of the Spectre files gave the counts in
    `population_frequencies.csv` for every declared population.
- SingleCellExperiment is a new suggested package and is in the Docker image.
  The FCS files and tables need no new package.
- `colData` holds the gated labels by name, in `population`, because converters
  do not carry CATALYST's `cluster_codes` along with `cluster_id`.
- The manual shows how to convert the object to `.h5ad` for Scanpy. The
  whole-blood object was converted with anndataR and with zellkonverter: both
  files have its 86,119 cells, 14 markers and values, and Scanpy clustered and
  plotted the one from anndataR.

## The events left after each step, as FCS files (`--export-filtered-fcs`)

- **`--export-filtered-fcs` writes one folder per step under `filtered_fcs/`**,
  each with one file per sample: after saturated events are removed, after
  unstable intervals or PeacoQC, after the leukocyte, singlet, live and CD45
  gates, and per declared population. Name the steps wanted, or `all`.
  - The rows are copied from the original file. Nothing is transformed.
  - `--filtered-values stored` (default) keeps the stored values and the
    spillover matrix. `compensated` writes linear compensated values without
    the matrix, for programs that do not compensate when they read a file.
  - `event_filter.csv.gz` gives each event's position in the original file and
    the first step that removed it. `filtered_fcs_index.csv` gives the events
    before and after each step.
  - A step that leaves no events is recorded in the index and not written,
    because flowCore cannot read an FCS file without events.
- On a conventional whole-blood cohort, the rows of all 379 files equalled the
  original files', and the events per gate and population equalled
  `gate_counts.csv` and `population_frequencies.csv`. The run's other tables
  did not change.

## Samples with their own compensation or unmixing error

- **`unmixing_qc.csv` and `unmixing_qc.png`** name the samples whose residual
  spillover the other samples do not share, such as a file compensated with
  another day's matrix. `residual_spillover_pairs.csv` judges each pair by its
  median over samples and cannot show one.
  - A marker pair is sample-specific when it carries a residual in this sample
    and its slope lies more than 3.5 scaled MAD from the panel's median slope
    for that pair (the modified z-score limit of Iglewicz and Hoaglin, 1993).
  - A sample is named with at least three such pairs and more of them than 3.5
    scaled MAD above the panel's median count. Five samples are needed.
  - Over- and under-compensation are counted apart, because co-expression looks
    like under-compensation.
  - The sample is kept. This is a warning to look at its matrix or reference
    controls.
- **Each flagged sample has its own figure in the report**,
  `unmixing_qc/<sample>.png`. The top shows how far each marker shifts in cells
  bright for another one, against all other samples. Below, the three worst
  pairs: the marker's signal in cells negative, dim, middle and bright for the
  other marker, beside a typical sample. The bright cells are the ones the top
  measures. When compensation is right the four stand above each other. A
  sample whose spillover matrix was flagged in `compensation_status.csv` gets a
  figure as well. `fig_unmixing_sample()` draws it.
- **Tested by changing the spillover matrix of one sample at a time** on a
  conventional whole-blood cohort, for each of 22 samples, with gates and cuts
  held. The limits above were set beforehand. The number of samples named:

  | Change to the matrix | too low | too high |
  |---|---|---|
  | every coefficient by 50% | 22 | 22 |
  | every coefficient by 20% | 19 | 22 |
  | every coefficient by 10% | 4 | 11 |
  | the three largest by 0.10 | 15 | 16 |
  | the three largest by 0.05 | 2 | 8 |
  | the largest one by 0.10 | 2 | 2 |

  - No other sample was newly named in any of these tests. Unchanged, one
    sample was named, for possible under-compensation or co-expression.
  - One wrong coefficient therefore rarely names a sample. The pair is marked
    in `residual_spillover_samples.csv` (`sample_specific`).
- **The residual spillover screen now covers every sample**, not eight.
  Medians and verdicts in `residual_spillover_pairs.csv` can change.
  Samples are screened in parallel (`--threads`).

## Compensation status of every file

- **`compensation_status.csv`**, one row per file: whether a spillover matrix
  was applied, had no effect, could not be applied, or is absent.
  - It gives the matrix's largest coefficient and its pair, negative
    coefficients, coefficients above 1 and the condition number.
  - `matrix_id` groups files with the same matrix, with the number of
    acquisition dates and days it was used over.
  - `flags` marks a matrix with no off-diagonal values, negative coefficients,
    coefficients above 1, and different matrices on one acquisition date.
  - The log warns when the files do not share one status.
- **A matrix that is zero off its diagonal is no longer called compensation.**
  It was reported as `compensated, file $SPILLOVER`; it is now `no effect`.
  No value changes.
- **Fixed: `miflowcyt.md` said the files' spillover matrix was applied to every
  file** when every file was declared unmixed in `$PnTYPE`, or when no matrix
  could be applied. It now says that no matrix was in effect.

## Two-marker mixture contours (`contour:`)

- **A population can be gated by a contour of a two-marker t mixture fitted
  in each sample**, within its parent or on the CD45+ cells:
  `contour: {markers: [CD14, CD16], toward: [high, low]}`.
  - The method is openCyto's `gate_flowclust_2d` (Finak and others, 2014,
    *PLoS Comput Biol* 10:e1003806): a bivariate t mixture fitted by EM with
    flowClust (Lo, Brinkman and Gottardo, 2008, *Cytometry A* 73:321), the
    cluster nearest a target, and the cells inside its 0.9 contour. For a
    bivariate t the contour is d² ≤ 2·F⁻¹(0.9; 2, ν), since d²/2 follows
    F(2, ν).
  - `toward` sets the target: the parent's 90th percentile on a `high` marker
    and its 10th on a `low` one. The nearest cluster is found with each marker
    scaled by its standard deviation. This translation is cyRAVEN's own.
  - The number of clusters is chosen by BIC from 1 to 4, with ν estimated.
    `k:` and `nu:` fix either; `level:` sets the contour.
    - openCyto fixes ν at 4. On simulated Gaussian clusters BIC then split
      them: 4 clusters found for 2, and 5 for 3. With ν estimated it found 2
      and 3.
    - ICL merged overlapping clusters, so it is not used.
  - Each fit is recorded in `contour_cuts.csv`: K, whether K reached the top
    of the range, the centre, scale and ν, and the number of events.
    `contour_gates_*.png` draws each sample's ellipse. The log notes fits
    whose K reached the top of the range.
  - The uncertainty bootstrap refits the mixture on m-out-of-n resamples of
    the parent, choosing K again each time. The spread of each population's
    percentage is one term of its budget (`fit of …` rows in
    `threshold_uncertainty.csv`).
  - `--export-gates` writes the contour as a Gating-ML 2.0 `EllipsoidGate`.
    - All 56 documents from the two cohorts below validate against the
      Gating-ML 2.0 schema.
    - Evaluated with flowCore's `ellipsoidGate`, every kept event was
      assigned as the run assigned it: 36,285 and 51,733 contour cells, no
      mismatch.
  - flowClust (MIT licence) is a new import.
- **On a 24-sample whole-blood cohort with manual gating**, classical monocytes
  were defined within one monocyte parent (22 samples fitted, 21 scored):
  - With a contour, Lin's CCC was 0.83 and the median error 0.28 points. A
    `pair:` line gave 0.56 and 0.92; one-marker cuts gave 0.25 and 0.96.
  - Without one sample, the contour gave CCC 0.96 and 0.25 points. In that
    sample manual gating counted 0.79% classical monocytes. Its monocytes form
    one cluster that the manual gate does not call classical, and a
    nearest-cluster rule takes it: 5.2% by the contour, 7.6% by the pair line.
  - K reached 4 in 20 of 22 fits. The range was set on simulations, not on
    this cohort. Fixing K at 2, openCyto's default, gave CCC 0.76; allowing 1
    to 6 gave 0.79.
- **On a 30-sample PBMC cohort without manual gating**, contours were fitted
  in 21 samples. Eight lack CD16 in their panel, and in one the monocyte
  parent held 88 events.
  - Of the events cyCONDOR also clustered, 97.3% of the classical contour's
    were in clusters it named monocytes, and 95.0% of the CD16+ contour's.
  - K reached 4 in 14 of 21 fits. With K from 1 to 6, the classical contour
    held 14% fewer events.

## Cuts within a parent after `--peer-cuts`

- **The cuts, pairs and contours within a parent are found again when
  `--peer-cuts` replaces a cut that gates the parent.**
  - Before, they were found on the old parent and the sample was then scored
    with them.
  - The sample's rows in `thresholds_within_parents.csv`, `pair_cuts.csv` and
    `contour_cuts.csv` are replaced.
  - On the whole-blood cohort, one sample's monocyte parent held 2 events
    when its cuts were looked for and 2,961 when it was counted, so no cut
    was found within it.
  - On the PBMC cohort, 19 of 30 samples had a replaced cut on a marker
    that defines the monocyte parent.

## The Docker image needs nothing from the host

- **pandoc is in the image**, so the vignettes and R Markdown reports render
  with the image's own R.
- **AutoSpectral's reference spectra are in the image** at
  `/opt/cyraven/reference-spectra`, for `--reference-spectra`.
  - They are fetched from one pinned commit at build time and shipped with
    their licence (AGPL-3.0-or-later).
  - They are not part of the cyRAVEN source.

## Documentation rewritten

- The home page is the quick start: the demo, the input files and the command
  that makes each template (`--write-samples`, `--write-template`, exporting a
  file's spillover matrix to CSV), `--check`, the run, and a table of gating
  adjustments. The PDF manual opens with it.
- "Get started" is now **Inputs and options**: every sheet column, config
  section, control, compensation and count input, the `source` values, task
  recipes and every option, as tables.
- **About** is the one page that explains why each step works as it does.
  Advanced, Gallery, Limitations and the flow cytometry terms page keep the
  facts, commands and tables. About 52,000 words became 16,000.

## Declared gates in Gating-ML, and an inherited `any_of` fix

- **`--export-gates` also writes, per sample, the gates its declared
  populations were counted through** (`declared_gates/<sample>.gatingml.xml`,
  ISAC Gating-ML 2.0; Spidlen and others, 2015, *Cytometry A* 87:683).
  - The scatter, singlet, live and CD45+ gates come first. Each population
    follows under CD45+, with that sample's own cuts:
    - its one-marker conditions as a rectangle;
    - a `pair:` cut as a polygon;
    - an `any_of` as a Boolean `or`.
  - A pair line stays exact. The analysis scale is the Gating-ML transformed
    scale times a constant per marker, so the line is straight on both. The
    side of the line is written as the half-plane clipped to a square far
    beyond the data.
  - Some steps are not regions of the measurement space, so they cannot be
    gates and are left out:
    - margin events, PeacoQC, `--drop-unstable-events` and the per-file
      subsample, which remove events before any gate;
    - the capping `--keep-margin-events` applies before compensation.
  - Checked with flowCore's Gating-ML classes on every sample of two cohorts:
    every event the run kept is assigned as the run assigned it.
    - One cohort ran with the default margin handling.
    - The other ran with `--keep-margin-events`, where the capping changed no
      assignment.
    - With `--keep-margin-events` on the first cohort, up to 122 of a
      sample's CD45+ events changed side.
- **A child that re-cut a marker of its parent's `any_of` could be larger
  than its parent.**
  - `parent:` copies the parent's conditions into the child and places the
    child's cuts inside the parent. An inherited `any_of` was then evaluated
    at the child's cuts, so cells that failed the parent's `any_of` passed
    it in the child.
  - It is now evaluated at the cuts of the population that declared it.
  - On a 24-sample whole-blood cohort, a classical monocyte population (CD14
    above and CD16 below, inside monocytes declared with an `any_of`) held
    more cells than its parent in 7 samples.
  - Neither validation cohort's specification has an inherited `any_of`.

## Limits of declared gating

- **Cells claimed by two lineages are no longer given to the one with more
  conditions.** For the single label per cell, an overlap of two definitions
  that are not nested is now one of two kinds (`definition_overlaps.csv`,
  columns `kind` and `common_ancestor`):
  - `cross_cut`: a third declared population is contained in both, as
    Monocytes is in classical and HLA-DR-low monocytes. The cell keeps the
    label with more conditions, as before.
  - `competing`: none is, as with NK cells (CD3- CD56+) and non-classical
    monocytes (CD3- CD14- CD16+). The cell is labelled "Several
    definitions". `overlap_resolution.csv` counts these per sample.

  This changes the compositional tests and the embedding colours, not
  `population_frequencies.csv`. On a 30-sample PBMC cohort, 2.7% of CD45+
  cells were contested. The most-conditions rule agreed with the same run's
  corrected definitions on 23% of them: 12,950 cells it called non-classical
  monocytes are NK cells, and 2,910 are B cells. Labelling them by their
  nearest unambiguous neighbours agreed on 35%. Contested cells sit where both
  definitions' clear cases are excluded, so the vote follows the nearer cut,
  not the cell. That rule is therefore not offered.
  - `--overlap-label conditions` restores the old rule.
  - `--ambiguous-label` still labels every overlap "Several definitions",
    cross-cuts included.
- **`cuts_across:` and `label: false` in a population definition.**
  - `cuts_across: [A, B]` declares an overlap legitimate when no common
    population is declared. The shipped `config_cohorts.yaml` uses it for
    NKT-like cells across CD4 and CD8 T cells, which its comment already
    described.
  - `label: false` keeps a population in every table but out of the single
    label.
- **`population_purity.csv`: does a population hold cells another lineage
  claims?** The phenotype heatmap shows a wrong definition only to someone
  reading it. The table reads it for the markers where the reading is
  unambiguous: the lineage markers (required `above`) of definitions that
  could match the same cells and are neither the population's own subsets nor
  subsets of the same lineage. Per sample, it gives the share of the
  population above each such marker's cut, and whether the marker has a
  density minimum inside the population. It is descriptive: no flag, no count
  changes.
  - On a PBMC cohort's first specification it named non-classical monocytes
    holding CD56+ cells (median 3.9%, a minimum in 11 of 22 samples) and NK
    cells holding CD14+ cells (median 23%). The lab's corrected specification
    removed both by adding CD56- and CD14- to those definitions.
  - On the corrected specification it still names granulocytes split by CD16,
    and B cells by CD16 in 17 of 22 samples. A marker that is not
    lineage-specific can split a population for biological reasons, which is
    why the table sets no flag.
- **`pair:` cuts along the diagonal of two markers.** One cut per marker
  cannot separate two populations that overlap on each marker alone and
  separate only on the two together. `pair: {markers: [CD14, CD16], toward:
  [high, low]}` declares such a boundary:
  - Each sample's direction is chosen within 40° of the declared one, in the
    plane of the two markers scaled by their median absolute deviation, at the
    deepest density valley. The projection of every cell onto it is then cut
    like a marker, so fallbacks, scoping under `parent:`, uncertainty and the
    QC figures apply unchanged.
  - Where no direction shows a valley, the line runs at the declared angle
    through the corner where the two markers' own CD45+ cuts meet (source
    `pair_corner`, flagged). The tail rule cannot be used: it needs a negative
    population, and on monocytes alone it put a whole classical cluster on the
    CD16+ side.
  - `pair_cuts.csv` and `pair_gates_*.png` record each sample's line.
    `angle_at_limit` marks a direction at the edge of the range tried, where
    one marker separates the two populations better than the diagonal does.
  - It is opt-in and changes nothing in a specification without `pair:`.
  - Tested on a 24-sample whole-blood cohort with manual gating, within one
    monocyte parent (20 samples):
    - Classical monocytes defined by `pair:` agreed with manual gating at
      Lin's CCC 0.74, median error 0.92 points.
    - One-marker cuts in the same parent agreed at 0.14. A CD14 cut found
      again inside cells that nearly all carry CD14 has no valley, and its
      tail gate sat above them in 5 of 20 samples.
    - An earlier comparison that favoured a CD16 cut (CCC 0.82) was measured
      with the inherited `any_of` error fixed above.
  - Ten of the 14 cuts placed at a valley chose a direction at or next to the
    edge of the range: in that panel the monocyte subsets separate mostly
    along one marker, not on the diagonal.
- **A `pair:` cut's uncertainty includes its direction.** The bootstrap
  resampled only the projection at the chosen direction, which leaves out a
  step the data decide; a bootstrap has to repeat every data-dependent step
  of the estimator (Efron and Tibshirani 1993, *An Introduction to the
  Bootstrap*, ch. 6).
  - Each replicate now chooses the direction again, centring and scaling
    included. `threshold_uncertainty.csv` gains a row `direction of
    <channel>` with the spread in degrees.
  - In the frequency budget, the line is turned by plus and minus that spread
    about its anchor: the corner for a `pair_corner` line, otherwise its point
    nearest the parent's median.
  - A `pair_corner` cut is a linear function of its two markers' cuts, so its
    uncertainty is propagated from theirs (JCGM 100:2008, eq. 10). Before, it
    was resampled as though a valley had placed it.

## Uncertainty, explore and channel-listing fixes

- **Frequency uncertainty was dropped for a whole sample when the
  specification used `parent:`.** Assigning a within-parent cut's term looked
  up the marker in every population's cut scope, and failed on a population
  that does not scope that marker. The error was caught, and every
  population's `u_pct_points` and budget for that sample were left out
  without a message. Any specification with a `parent:` population beside
  others was affected; neither validation cohort's specification was.
- **`explore_cells.csv` gains `file_event`**, the event's number in the FCS
  file, beside `event_index`, the row among the events explore read. Explore's
  clusters can now be passed back through `--external-labels`, which joins on
  `file_event`, without re-reading each file.
- **`--list-channels` applies `--ignore-channels` and
  `--panel-optional-markers`.** It compared the files as recorded, so it could
  suggest a fix but not confirm that it merges the cohort into one panel. It
  now reports the number of panels with and without the options, labels
  ignored channels, and names only the differences that remain.

## Batch, longitudinal and QC checks

- **Which groups were acquired on which day.** Every run that reads `$DATE`
  now writes `acquisition_design.csv` (one row per acquisition date: samples,
  controls, per group and per timepoint) and `acquisition_design_checks.csv`,
  report only. On a conventional cohort the checks name what a Cramér's *V* of 0.9 stands for:
  one patient group shares no acquisition date with the controls, and every one of its samples
  was acquired after the last control, so no correction or stratified test can
  separate the two. A declared `--batch-column` with a level spanning several
  dates is named. On a spectral cohort's sheet `batch` was a well prefix, and one well spanned
  nearly every acquisition day. The dates are then examined as well, and get
  their own rows in `batch_mixing_stats.csv` and `batch_group_confounding.csv`.
  The distance from samples to the nearest control acquisition is reported:
  FMO controls acquired once can lie weeks from the samples they set
  cuts for.
- **Drift with calendar time, inside the reference group.** Where batch and
  group are confounded, a difference between batches is instrument and
  biology at once. Inside the reference group (its first visit on a
  longitudinal sheet) a trend with acquisition date is the instrument, the
  reagents or the handling. `drift_over_time.csv` gives, for each cut,
  abundance and population intensity, Spearman's rho with date, a Theil-Sen
  slope per 30 days with a bootstrap interval, and the change over the span in
  SD. `drift_over_time.png` is a Levey-Jennings chart of the cuts.
  `drift_over_time_outside.csv` lists samples of other groups acquired outside
  the reference dates, to which the trend cannot be carried over. Descriptive;
  nothing is gated on it.
- **A shared-day sensitivity test.** `shared_day_sensitivity.csv` compares
  each group with the reference only on acquisition days holding both, by the
  van Elteren test (ranks within day, weighted 1/(n + 1)), with its p taken by
  permuting labels within days: exactly when the arrangements are few, by a
  seeded Monte Carlo otherwise. It gives the within-day and unstratified
  median differences, the samples used of all, and the smallest p the days can
  give at all. On a conventional cohort where one patient group shared three days with the controls,
  no result could go below p = 0.125 for
  most populations; a group that shares no day is reported as not separable from
  acquisition date. A sensitivity analysis beside the main tests; not run on
  repeated measures. Listed in `statistical_methods.csv`.
- **A residual spillover screen.** `residual_spillover_pairs.csv` checks the
  compensation or unmixing for every ordered marker pair on up to eight
  samples: CompensAID's Secondary Stain Index (Olsman et al. 2026) on the
  run's own cuts, and AutoSpectral's residual slope on the linear scale with
  its coverage, both reimplemented. SSI alone confuses a cell type's lower
  background with over-compensation: on conventional whole blood with the files' own
  matrix, CD19 -> CD56 and CD19 -> CD3 sit at SSI -1.8 and -1.3 equally in the
  dimmest and brightest B cells. A pair is therefore flagged only with a slope
  among the receiver-negative source-positives (|z| > 1.96). Checked by
  scaling one CD4 -> CD19 spillover value (BV570 into BV605, 0.561): the
  residual slope moved from -0.007 at the files' value to -0.046, -0.085 and
  -0.163 at +5, +10 and +20%, and to +0.032, +0.070 and +0.148 at -5, -10 and
  -20%; the pair was flagged over-compensated from +10%. Under-compensation of
  the same size is caught by the slope but stays inside SSI +1 until -20%.
  With the files' own matrix three pairs remain flagged with a trend (HLA-DR ->
  CD56, HLA-DR -> CD3, CD14 -> CD56); whether those are matrix errors or
  brightness differences between HLA-DR+ cell types is not decided by the data.
  Diagnostic only, under the same switch as the spreading report.
- **The residual SSI now reproduces CompensAID's.** CompensAID 0.99.7 was run
  in a container on 3 conventional and 3 spectral files, preprocessed as its vignette
  does. Given CompensAID's own cuts and events, cyRAVEN's SSI first differed
  by up to 3.5 on a pair: CompensAID's segments start at the smallest
  positive, its width uses the positives' receiver values as well, and an
  event on a segment boundary counts in both segments. With 50 events as the
  merge minimum that one event decides merges (one sample's CD16 -> CD8: SSI
  -2.59, not 0.96). These rules are now copied: over 2,449 pairs the largest
  difference is 0.005, CompensAID's rounding. Within a full run the two
  answers differ for a reason that is not the code. cyRAVEN screens CD45+
  events after its own cleaning; CompensAID screens every event left after
  PeacoQC. On the three spectral files CompensAID flagged 233 pairs below -1 and
  cyRAVEN 31. The same calculation on every event, with cyRAVEN's arcsinh and
  cuts, flagged 228. With CompensAID's logicle it flagged 223, and with
  CompensAID's events and cyRAVEN's cuts 222. The event set, not the cuts or
  the transform, makes the difference. Also: a marker without a linear
  inverse now loses only its own residual slopes (one scatter channel gated
  in `config_cohorts.yaml` had emptied every slope), and scatter
  channels are no longer screened.
- **Expected spreading from the panel's reference spectra.**
  `panel_spectral_complexity.csv` maps each marker's channel to a fluorochrome
  and takes its spectrum from AutoSpectral's library for the files' `$CYT`. It
  gives AutoSpectral's cosine similarity and hotspot per pair, and the panel's
  complexity index (the spectra's condition number). The library is read at
  run time from `--reference-spectra` or an installed AutoSpectral and is not
  shipped, since it is AGPL. On a 26-colour ID7000 panel the values equal
  AutoSpectral 1.9.0's own functions exactly, run in a container. 20 of 26
  fluorochromes have an ID7000 spectrum and the complexity index is 4.34. The
  six without one are listed in `panel_unmatched_fluorochromes.csv`; they are
  vendor-specific dyes and tandems absent from the library.
  `spreading_pairs.csv` gains `expected_hotspot`. On that panel's files it
  agreed only weakly with the spreading the cells showed (Spearman 0.11 over
  304 pairs, p 0.053), so it ranks panel designs and does not stand in for the
  measurement.
- **Single-stain controls are checked before they make a row.**
  `single_stain_controls.csv` refuses a control, with the reason, when it has
  fewer than 200 positive or negative events, when its positives are not above
  its negatives on its own detector, or when their median is at 99% of the
  detector's range. It warns when more than 1% of positives sit there, when a
  receiver rises more than the primary, and when the file name names another
  detector than the one the control is brightest on. These checks follow
  GateLab's `spilloverEstimate.ts`, where a control brighter elsewhere is a
  warning, not a refusal. `spillover_spreading_matrix.csv` gains each
  coefficient's standard error (1.2533 robust SD / sqrt(n) per median, as
  GateLab). It also repeats the coefficient and Nguyen's SS with negatives
  matched to the positives on log scatter (k = 5, as spectracle and
  AutoSpectral do), and adds AutoSpectral's secondary spill and SSI against an
  unstained control. Each control's particle type comes from the scatter-core
  check. Run on the 8 bead controls shipped with NMF-RI (Cytek Aurora, raw
  detectors), all 8 were used and none warned. Matched and unmatched
  coefficients agreed (median relative difference 0.06%), as they should on
  beads, and every coefficient had a standard error. Against blood cells, on
  another instrument, the beads read as bead-like (scatter core 10^-4.1
  against 10^-1.8). On raw detectors the secondary SSI of a neighbouring
  detector is large (up to 1,725 for PE into B5); AutoSpectral defines it for
  unmixed controls. Neither validation cohort has single stains. The checks
  were therefore run on the 40 published PBMC single stains of OMIP-069
  (figshare 10.6084/m9.figshare.25901635, Aurora, raw and unmixed). Spill
  rows were compared with the Aurora library spectra and with spectracle's
  spectra from the same files. In the 21 controls whose positives differ in
  side scatter from their negatives (monocyte, DC and B-cell markers),
  scatter-matched negatives brought the row closer in the autofluorescence
  detectors: 19 of 21 against the library and 20 of 21 against spectracle.
  The median error fell from 0.18 to 0.056. In the other 19 controls matching
  changed little. Three faults were found and fixed. First, on raw detectors
  four dim stains (CD25 PE-Fire 700, NKG2C PE, PD-1 BV785, CD314 BUV615) took
  UV7, the autofluorescence peak, as their own detector. With an unstained
  control the primary is now the rise above it, and 38 of 40 primaries match
  spectracle's. Second, an unmixed autofluorescence channel can no longer be
  a primary. Third, "brighter elsewhere" is judged on the matched
  coefficient. Unmatched, it had flagged four DC, monocyte and B-cell
  controls in the autofluorescence detectors; matched, all four were below 1.
  The file-name check now matches `APC.Fire810` in `APC-Fire 810`, where
  `APC` alone had matched. What remains flagged on the unmixed controls is
  CD123 Super Bright 436 (brightest on BV510), TCRgd PerCP-eFluor 710
  (brighter in the AF channel; about 70% of its events are bright on B14,
  against 874 for the unstained 99th percentile) and IgM BV570 (brighter in
  BV510 after matching). The large secondary SSIs come almost entirely from
  the first two: median |SSI| is 0.10 over all pairs, and up to 27 for TCRgd.
- **A mixed-effects abundance model for repeated measures (`--mixed-model`).**
  The paired tests drop donors with missing visits: on a longitudinal sheet the
  Friedman omnibus used about half the patients. `mixed_abundance_stats.csv` fits
  diffcyt's binomial GLMM form (Weber et al. 2019) per population with lme4:
  exclusive-label counts out of CD45+, random intercepts per donor and per
  sample, optionally acquisition day (`--mixed-random acquisition_date`), and
  tests the visit, a between-donor group and their interaction. Every sample
  enters. The chi-squared likelihood-ratio p was measured on a longitudinal layout
  first (incomplete donors, few samples per day; 1000 null data sets per setting): it
  rejected 7-11% at 0.05 for the visit and up to 18% for the interaction with
  day. The p is therefore a parametric bootstrap (`--mixed-bootstrap`, default
  199), which rejected 2-5% on 250 null data sets of the same layout. Where
  day and the per-sample intercept cannot be told apart (about one sample per
  day) and the fit sets the per-sample variance to zero, day is dropped and
  the population refitted; on a real subset that variance collapse had
  shrunk a standard error from 0.23 to 0.033. lme4 is a suggested package.
- **The suggested `--ignore-channels` pattern now matches Sony's
  autofluorescence channels.** On the ID7000 the bracket is only in `$PnN`
  (`[AF color 2]-A`); the resolved name is `$PnS`, `AF color 2 - Area`. The
  log, README and vignette suggested `'[AF color*'`, which matched neither
  ID7000 AF channel. They now suggest `'*AF color*'`, which matches both
  spellings. The autofluorescence test is a named function with tests pinning
  that `AF488-A` and `AF700-A` (Alexa Fluor stains) are never
  taken for autofluorescence.

## Fixes from the scientific audit

- **Gate uncertainty describes the gated parent, not 20,000 events.** Bootstrap
  replicates are capped at `--uncertainty-max-events` (20,000), and their spread
  was reported as is, so every parent above 20,000 events had its sampling
  uncertainty overstated, about 2.1x at 250,000 events. The spread is now
  rescaled to the parent's size, at the rate each cut converges at: the cube
  root for valley and tail cuts, the square root for quantile cuts (measured
  on a PBMC file: 0.37, 0.33, 0.59). `basis` in `threshold_uncertainty.csv`
  says when it was applied. Every `u_*` column and the gate-uncertainty ratios
  in the statistics tables become smaller for large parents.
- **A population's defining markers are no longer tested in it.**
  `marker_state_stats.csv` tested every marker in every population, CD3 in T
  cells included: 100% positive in every sample, p = 1, and one more test in the
  BH family of every real one (70 of 697 percent-positive tests on a validation
  cohort). Those pairs are left out, and the log says how many.
- **A missing CD45 uncertainty term is counted.** When the CD45 cut came from
  the debris reference, a control or the other samples' median, its
  uncertainty cannot be resampled and the parent term is absent from
  `u_pct_points`; `n_terms_missing` said 0. It now counts it (8 of 30 samples
  on a validation cohort).
- **Spearman p-values are exact at small n.** The clinical associations used
  the t approximation down to n = 4 (perfect agreement at n = 5: exact p
  0.017, approximation 4e-24). They now use R's exact algorithm without ties,
  every permutation of the midranks with ties up to n = 8, and a seeded
  permutation test above that up to 60, as the rank tests do.
- **Zero shares in the compositional test are replaced at each sample's own
  detection limit.** The replacement was 65% of the smallest non-zero share
  anywhere in the table, so a 3,000-event sample's zeros were set by a
  250,000-event sample's rarest label. It is now 65% of one event in that
  sample's CD45+ count (Martin-Fernandez et al. 2003).
- **Batch drift is scaled by the within-batch spread.** `emd_over_mad`
  divided by the MAD of the batches pooled, which contains the shift being
  measured: two batches far apart read about 1.35 however far apart they were.
  It now divides by the median of each batch's own MAD; the column is
  `within_batch_mad` (was `pooled_mad`).
- **A spillover matrix naming detectors the file lacks is refused when they
  spill into present ones.** Only the present detectors' sub-matrix was
  inverted, which is not the compensation the full matrix defines. The file is
  now used as stored and its compensation status says why.
- **Subcluster shifts no longer move the next panel's UMAP.** Their Cliff's
  delta subsampled 2,000 cells from the global random stream inside the
  per-panel loop; it is now computed exactly from all cells and draws nothing.
- **`normality_tests.csv` tests the scale the t-test uses.** Shapiro-Wilk and
  Brown-Forsythe ran on raw percentages while `parametric_tests.csv` tests
  logits; they now run on the logit too (column `tested_on`), median and IQR
  still in percent.
- **`--subsample rare` draws by inverse density, with exact weights.** The
  weight was the distance to the 20th neighbour, the 13th root of the inverse
  density with 13 markers, so a population 100 times sparser was drawn only
  1.4 times more often. It is now r_k^d. Cells are drawn by randomised
  systematic sampling with inclusion probabilities min(1, c w) (density-
  dependent downsampling as in SPADE, Qiu et al. 2011, with a fixed sample
  size), so `sampling_weight` is exactly the reciprocal inclusion probability.
- **Percent positive within a population uses that population's own cut.**
  HLA-DR, CD38, CD25 or CD69 positivity inside T cells was read against the
  CD45+ cut, which sits between the bright monocytes and B cells and the rest,
  so activated (dim) T cells were counted negative and the share moved with
  each sample's monocyte content. `pct_positive` in `population_marker_mfi.csv`
  and `functional_markers.csv` is now against a cut derived on the
  population's own events by the same rule (`positive_cut`, `cut_scope`); the
  CD45+-cut share stays beside it as `pct_positive_cd45_cut`. Defining markers
  and populations under 200 events keep the CD45+ cut. Every marker-state,
  functional-marker and clinical-marker test reads the new column.
- **Monocyte subsets follow the consensus nomenclature in explore mode.**
  Explore's intermediate monocytes were the CD14-dim band, which is the
  non-classical level; they are now CD14++ CD16+ (HLA-DR+ where the panel has
  it), and the labels read CD14++ / CD14dim CD16++ (Ziegler-Heitbrock et al.
  2010). The cyRAVEN article and the cohort config say the same.
- **The scatter, singlet and viability gates are in the uncertainty budget.**
  Only the marker cuts and the CD45 cut had terms; the first three gates,
  which move every population's denominator, had none, and within-parent
  (`parent:`) cuts were held fixed. Each now gets a term by the same rule:
  its cut re-derived on bootstrap replicates, displaced by its uncertainty,
  the other gates held. `uncertainty_budget.csv` and
  `threshold_uncertainty.csv` list them; a gate that cannot be resampled is
  counted in `n_terms_missing`.
- **`cells_per_ul` accounts for dead leukocytes.** The blood count's WBC
  includes dead cells while `pct_of_cd45_pos` is a share of live CD45+ cells;
  the share is now scaled by each sample's live fraction of CD45+ singlets
  before it multiplies the WBC, as dual-platform protocols require.
- **`--viability-dead-side`.** The live gate assumed dead cells are bright,
  true of every amine-reactive and DNA dye, and a named live-cell dye
  (calcein-AM) was gated backwards without a word. `--viability-dead-side
  lower` mirrors the rule; a named marker that is not a known dead-cell dye
  and has no side declared is gated as before, with a warning.
- **Kruskal-Wallis p-values are exact-by-permutation for small groups.** With
  any group under five values the omnibus p now comes from 20,000 seeded
  permutations of the ranks, not the chi-square approximation, which at three
  or four per group is conservative (it rejected 1.2% of null datasets at a
  nominal 5% for 3 x 3) and missed real differences. Group comparisons,
  marker state, clinical associations, threshold drift and the compositional
  covariate check all use it.
- **`frequency_uncertainty.png` compares like with like.** Its count of
  populations whose uncertainty is as wide as the between-sample spread set a
  standard uncertainty against an interquartile range (about 1.35 SD); the
  spread is now a robust SD (IQR / 1.349), and the subtitle says so.
- **No clinical interval from an arm of two or three.** The two-group
  bootstrap interval was gated on the total n, so a 2-against-14 split quoted
  an interval built from three distinct resamples of the small arm; it now
  needs four patients in each arm.
- **Cliff's delta carries a 95% interval in every rank-test table.**
  `group_comparison_stats.csv`, `functional_markers_stats.csv`,
  `population_ratios_stats.csv` and `marker_state_stats.csv` gain
  `cliffs_delta_ci_low` and `cliffs_delta_ci_high`, a percentile bootstrap
  stratified by group (none below four values per group). The volcano caption,
  which already promised an interval, is now true.
- **Positivity tables name the rule behind each cut.** `population_marker_mfi.csv`
  and `functional_markers.csv` gain `cut_source` and `cut_needs_review`; a
  share judged against a fallback cut with no density support is no longer
  tested in `marker_state_stats.csv`, and the log says how many were left out.
- **Scatter gates are not reported as markers.** A specification that gates
  on SSC-A put SSC-A into `population_marker_mfi.csv` and tested it as marker
  state; those tables now hold stained markers only.
- **`cells_per_ul` has an uncertainty.** `cells_per_ul_u` combines the share's
  total uncertainty with the blood count's own relative error, read from an
  optional `wbc_cv` column of the patient table; `cells_per_ul_u_basis` says
  when the WBC's error was not supplied and is therefore not included.
- **Documentation corrected where it misstated the method.** The newcomer
  page's worked example no longer requires CD45 twice, and its tail-gate and
  singlet descriptions match the code (side declared, not inferred; a lower
  bound only). The scatter gate is described as the lowest qualifying minimum,
  the fallback order as valley, control, tail gate, quantile. Per-marker
  cofactors are described as available and why they are not the default;
  explore mode as using single cells; the Gating-ML export as on the analysis
  scale with its transformation declared; and the gating QC's red as a
  quantile fallback, or a tail gate without `--adaptive-gates`.

## Found by the independent cyCONDOR comparison

- **Saturation is judged from the data, not from `$PnR` alone.** An event
  above a floating-point channel's declared range was removed as saturated.
  On a 30-file spectral cohort, one file declared an SSC-A range of 16,384:
  8.8% of its events lay above it, up to 469,932, spread on continuously with
  no more than three events sharing a value. They were the file's largest
  cells, not saturated ones, and removing them moved its scatter gate. An event
  is now saturated when it sits at the top of an integer channel, in a pile of
  identical values at or above the top (at least 10 events, or 0.01% of the
  file), more than ten times above the next value below it (the 6.8e8
  strays), or above the top of a channel whose data stop short of it (fewer
  events in the band from half the top to the top than a quarter of those
  above). The last is what a digital instrument writing the area of a clipped
  pulse produces: on a conventional cohort about 2,000 events per file lay
  above the top in ten or more channels at once, no two alike, while the cells
  stopped at half the top; they are still removed. Other values above the
  declared range are kept, counted in
  `margin_events.csv` (`above_declared_range`, `pct_above_declared_range`,
  `above_range_channels`), and a channel with more than 1% of its events
  there is named in a warning about the file's header. On the spectral cohort
  0.001% to 0.01% of each file is now removed; on the conventional one 0.07% to
  1.3%, as before, with at most 0.2% kept.
  `--keep-margin-events` still caps every value at the declared range.
- **Two outputs no longer vanish silently.** `threshold_batch_drift.csv` was
  not written when any batch had fewer than three samples, because every marker
  was then skipped; small batches are now left out of the test and named
  (`groups_left_out`). `edger_nested_stats.csv` was not written when any
  population's parent count was missing in a sample (a marker absent from a
  file); those populations are now left out, named in the log, and the rest
  tested.
- **A patient table with a row per visit is collapsed to one row per patient.**
  A table repeating each patient once per visit made every later join on
  `patient_id` multiply the cells, and the run stopped in the embedding with a
  data.table cartesian-join error. Rows of one patient that agree are now
  collapsed (blanks filled from the other rows), and rows that disagree stop
  the run naming each conflict, as the sample sheet does.
- **A supplied spillover matrix is matched in whichever spelling fits.**
  `--spillover` renamed a matrix's detectors to the data's `make.names`
  spelling only when none matched as written, so one coincidental match (a
  `TIME` column) left the other detectors unmatched and the whole matrix was
  refused ("names no data column"). The spelling matching more data columns is
  now used.
- **Gates for another tool's labels are fitted on the labelled cells.**
  `--external-labels` counted every cell without a label as a negative, but a
  tool that subsamples leaves most cells unlabelled, and their type is unknown.
  In one comparison 5.3% of embedded cells carried a cyCONDOR label and
  every held-out F1 was 0.02-0.11 for that reason. Unlabelled cells are now left
  out; give removed cells a label of their own to score them as negatives.
- **A lineage stain with no positive cells is flagged.** Five samples of a validation cohort
  have almost no CD3-positive cells (0.007-0.26% of CD45+, against 7-59% in the
  rest), with a CD3 cut borrowed from the other samples. `lineage_staining.csv`
  gives, per sample and lineage marker, the share of CD45+ cells above a
  reference cut common to the panel (the median of the cuts found at a density
  minimum) and the cohort median of that share. Where the sample's own cut had
  no density minimum and the share is under a tenth of the median,
  `suspect_failed_stain` is set, the cut is marked `needs_review` and the log
  names the sample. The populations are still reported and tested, as cyCONDOR
  reports every cluster in every sample: a failed stain and a sample with almost
  none of those cells cannot be told apart from the data, so the user decides
  whether to leave the sample out. The share is not read above the sample's own
  cut: on conventional whole blood the CD16 tail cut lay above the neutrophils in five
  samples whose manual gating found normal NK cells and granulocytes. A
  density-minimum cut is evidence of staining unless it lies more than 3.5
  robust SDs below the panel's other ones (`cut_low_outlier`): on a validation
  cohort an Otsu split at 0.20, against a reference of 4.06, called 51.5% of one
  sample's cells CD16-positive in a file with no CD16-bright cells.
- **Overlapping definitions are named.** When two definitions, neither nested
  in the other, match the same cells (NK cells and a non-classical monocyte
  definition without HLA-DR, for example), the exclusive label went silently to
  the one with more conditions. `definition_overlaps.csv` now counts every such
  pair per sample, the log names pairs above 1% of CD45+, and
  `--ambiguous-label` gives those cells the label "Several definitions".
- **Tail-rule cuts are flagged for review under `--adaptive-gates` too.** They
  were flagged only on the default path. No cut moves; the gating QC marks
  them red, and the marker-state tests leave out only fixed-quantile
  positivity cuts.
- **`unlabelled_cells.csv`.** The share of CD45+ cells no definition matches,
  and their side scatter beside the labelled cells'. When a median 20% or more
  is unlabelled with at least twice the side scatter, the log says these are
  most likely granulocytes that stay in every percentage's denominator.
- **Clinical variables that cannot be tested are named.** A categorical
  variable whose levels hold a single patient each (a free-text clinical field on a validation
  cohort) was skipped silently; the log and `clinical_variables_not_tested.csv`
  now give the reason and the subjects per level.
- **English values are not called untranslated.** A patient-table value that is
  already one of the translation map's English terms, in any case, passes
  without a warning; other unmapped values are reported as "not in the
  translation map, passed through unchanged".
- **`--export-cell-labels`.** Writes `cell_labels.csv.gz`: every CD45+ event with
  its number in the FCS file, its exclusive label and a 0/1 column per
  population, without embedding it.
- **Equal sampling under the total cap.** When the embedding's total cap
  applied, every sample was scaled by the same factor, so a sample below the
  equalising level lost cells too (14,058 CD45+ cells -> 4,957 embedded while
  the others got 7,052). The cap now fills to a common level: every sample
  takes the smaller of its cells and that level.
- **`staining_qc.csv` carries the saturated-event share.** `pct_margin_removed`
  and `margin_flag` (over 1%) per file; one file lost 9% at the SSC-A
  margin, which moved its scatter gate and was visible only in the log. Those
  events turned out not to be saturated (see the first item of this section),
  and are now kept.

## New options and methods

- **Empirical logit in the parametric tests.** Where the frequency table has
  each sample's count and parent count, the t-test, ANOVA and their normality
  checks use log((k + 0.5) / (n - k + 0.5)) (Cox 1970) instead of one offset
  for the whole table; the `transform` column says which was used.
- **`--edger` options.** `--edger-test ql` uses edgeR's quasi-likelihood F
  test (Lund et al. 2012), which carries the dispersion's uncertainty;
  `--edger-norm TMM` uses TMM library sizes; `--edger-nested` tests every
  declared population, nested ones included, as a share of its parent with a
  parent-count offset (`edger_nested_stats.csv`). With `--paired-column` the
  count model is now blocked by donor (`~ donor + group`), so repeated samples
  are no longer treated as independent; the `test` column says what was fitted.
- **`--state-test limma`.** Adds `marker_state_stats_limma.csv`: a moderated
  linear model on the per-sample marker medians (diffcyt-DS-limma; Smyth
  2004), donor-blocked under `--paired-column`, with BH and the two-stage
  Benjamini-Bogomolov adjustment (populations, then markers within them). At
  three samples per group the exact rank test cannot go below p = 0.10; the
  moderated test can. The rank test stays the primary result.
- **`sample_ordination.png`.** A PCA of whole samples, on their CLR population
  composition and on their per-population marker medians, coloured by group
  and shaped by batch (Nowicka et al. 2017): an outlier sample or a batch that
  separates the cohort shows before any test is read. Coordinates in
  `sample_ordination.csv`; descriptive only.
- **`--manual-frequencies` (with `--manual-map`).** Compares the run's
  percentages with manual gating as a step of the run: per population the
  bias, median absolute error, Bland-Altman limits of agreement and Lin's
  concordance (`manual_agreement.csv`), per sample the largest deviation, and
  every manual population that could not be compared with the reason (a parent
  other than CD45+, or no mapping). Names are mapped explicitly, never guessed.
- **`detector_settings.csv`.** Each file's detector voltage (`$PnV`) or gain
  (`$PnG`) per channel used, and its instrument and serial. The log names any
  channel whose setting differs between samples, any control acquired at
  settings other than the samples', and files from more than one instrument;
  files that carry no setting are reported as unknown, not as consistent.
- **Beads are not used as cell controls.** `scatter_core.csv` gives each file's
  scatter-core area (the tightest ellipse holding a quarter of the events in
  log10 FSC x SSC, by FAST-MCD concentration steps). A file more than ten
  times tighter than the samples' median is flagged bead-like, and a bead-like
  declared control is not used to set cuts unless `--allow-bead-controls`.
  On a spectral cohort the cells span -2.34 to -1.39 (log10 area), both
  control tubes included.

## Faster runs, same numbers

- The gate-uncertainty bootstrap runs one sample per core (`--threads`).
  Every draw is seeded by sample and marker, so the tables do not change.
- The gating QC densities are drawn unstacked (each panel holds one sample),
  which was most of that figure's time; LISI finds each cell's neighbours once
  for the observed labels and the 20 permutations; the rare-cell density
  weights compute only the distances they use.
- `--umap-fast` (opt-in) runs the UMAP's optimisation on every thread with
  uwot's `batch = TRUE`: about 2.5x faster, reproducible with a seed, but a
  different layout from the default. Gate-based numbers are unaffected.

## Five fixes found while documenting every feature on a validation cohort

- **Batch drift no longer tests sample attributes as markers.**
  `marker_batch_drift.csv` listed `age_years` as "differs between batches": the
  check took every numeric column of the cell table, and columns joined on from
  the sample sheet are numeric too. It now tests the embedding's features, and
  by default skips any column that is constant within every sample.
- **Conformance says when a cut was placed by a different method.** A baseline
  whose cuts for a marker all came from one control tube has no spread, so the
  tolerance fell to its floor and a new batch acquired without the control
  passed although its cuts came from the samples (CCR9 moved from 0.72 to 0.09
  on the arcsinh scale and passed). The baseline now records the share of each
  marker's cuts set by a control; where that share differs by half or more,
  the verdict is `method changed`, with the distance still shown. Baselines
  written before this are compared as before.
- **`--external-labels` joins on the file's own event numbers.** The help and
  the documentation said "event index within the file", but the join used the
  row after `--max-events-per-file` and margin-event removal. Each event now
  keeps its number in the FCS file through subsampling, margin removal,
  `--peacoqc` and `--drop-unstable-events`; `cells_umap.csv` carries it as
  `file_event`, and the label join uses it. The advanced article's cyCONDOR
  export example, which could not have run, is corrected.
- **`--check` writes nothing.** It created the output directory and, on exit,
  tried to write a run manifest for a run that never happened, printing a
  warning when the default directory was not writable.
- **A `--write-config` run is recorded as completed.** The run ends once the
  derived config is written, and that early return skipped the step that marks
  the run finished, so `run_manifest.txt` said `status: failed` for a run that
  had done what was asked.

## A yellow logo

The logo's hexagon is yellow (`#FFCC00`) where it was orange. The shape, the
raven, the wordmark and the white band are the same artwork: the masters in
`logo/` hold them pixel for pixel. The white letters gain a thin black outline,
because white alone is hard to read on yellow; that outline is the one thing
drawn over the artwork. The README, the package help, the report masthead, the
manual's title page, the site's hero and every favicon size come from those
masters, at the sizes they had.

The colours follow it, in the site, the PDF manual, the run report and the
illustrations in the articles. Yellow fills and buttons carry dark text. Yellow
is too light to be text or a thin line on a pale ground, so links, heading
numbers and thin marks use `#806600`, the same hue darkened to pass WCAG AA on
the paper. The raven's charcoal replaces the navy as the second colour. In the
site's dark mode the illustrations now stay light, because the filter that
darkens article images turns this yellow brown; data figures keep the filter.
Status colours in the report (ok, warning, stop) keep their meanings, and so do
the data palettes in `default_colors()`, which are chosen for separation between
populations and groups and have nothing to do with the logo.

## PeacoQC and edgeR, opt-in

Two published methods the documentation named as missing, now available. Both
are off by default, and neither changes a run that does not ask for it.

- **`--peacoqc`** removes the events PeacoQC (Emmaneel et al. 2022) flags
  before any cofactor, threshold or frequency is derived. Its input is prepared
  as the PeacoQC vignette prescribes (margins removed, compensated, logicle on
  the fluorescence channels) and run with `determine_good_cells = "all"`.
  `peacoqc_summary.csv` gives per file the events removed and the share each
  check flagged, and notes where PeacoQC did not run its isolation tree (it
  needs 150 time bins). It replaces `--drop-unstable-events` when both are
  given; `acquisition_qc.csv` still describes the acquisition as it was, and
  the MIFlowCyt record says the events were removed. On the 24 whole-blood files at
  25,000 events it removed a median 2.0% per file (0 to 14.5%), and the
  frequencies' median distance from the manual gating went from 0.49 to 0.47
  points.
- **`--edger`** adds diffcyt-DA-edgeR (Weber et al. 2019) on each sample's
  exclusive-label counts: populations with 3 or more cells in half the
  samples, no TMM normalisation, dispersion without a trend, a likelihood-ratio
  test of each group against the reference, BH. It is written to
  `edger_abundance_stats.csv` beside the rank tests, which stay primary, and
  `statistical_methods.csv` lists it as used. The tests run on the gated
  populations, not on clusters defined on a subsample, which was the objection
  to diffcyt as a whole.

PeacoQC and edgeR are Suggests, installed in the image; a run given either
option without its package stops before reading any file. `--drop-unstable-events`
with `--no-acquisition-qc`, which removed nothing without saying so, now stops
too.

## A second pass over the statistics, diagnostics and cluster names

Each item was shown wrong by the code, the cited definition or a simulation
before it was changed. Gates, thresholds and population frequencies change only
on a panel of more than 40 markers (the cofactor's marker subset) or under
`--drop-unstable-events` (which events acquisition QC flags).

- **Confounding is judged within cohorts.** A covariate confounds a comparison
  when it differs between cohorts and tracks the outcome *conditional on* the
  cohort. The association was tested across the pooled cohorts, where a real
  group difference makes any unbalanced covariate track the outcome by itself:
  two cohorts of ten, ages 30 and 55, a group effect and no age effect, read
  `HIGH` in 199 of 200 simulated cohorts. It is now a partial Spearman
  correlation with cohort held fixed (a rank *F* test for a categorical
  covariate): 5% `HIGH` there, 82% for a real age effect.
- **Batch alignment keeps every group on one scale.** Each group was aligned to
  the mean of its own batches' quantiles, so groups measured in different
  batches carried different batch effects: identical cells, batch 2 one unit
  high, one group in batch 1 only, came out 0.49 apart. The goal now uses the
  batches every group was measured in (0.02 apart). Where no batch holds every
  group nothing is corrected and `batch_correction.csv` says why; a forced
  correction there used to report "corrected" with the data unchanged.
- **`statistical_methods.csv` lists what the run wrote.** The t-tests, ANOVAs,
  Tukey, Games-Howell and Dunn, written by default to `parametric_tests.csv`
  and `posthoc_tests.csv`, were listed as not used; a paired signed-rank test
  as not declared; diffcyt as available through `--external-labels`, which
  turns labels into gates. Fisher's exact test, used for a categorical
  covariate, was listed as not used.
- **The paired effect size is the matched-pairs rank-biserial** (Kerby 2014),
  (R+ − R−)/(R+ + R−) on the ranks of |d|, the effect of the signed-rank test
  beside it. `rank_biserial` held the share of pairs up minus down, the sign
  test's effect.
- **Clinical association with marker intensity is tested within each
  population**, for the population and marker pairs `functional_markers.csv`
  reports. It took the median of the populations' medians per sample, which
  followed whichever population type the specification listed most and
  described no set of cells. `clinical_association_markers.csv` is keyed
  `population_marker` and carries `population` and `marker`.
- **The gate-uncertainty ratio is taken in the compared units.** With
  `wbc_per_ul` the group test compares cells/µL, and `difference_over_gate_u`
  divided that by an uncertainty in percentage points. Each sample's
  uncertainty is now carried into cells/µL by its own WBC.
- **Conformance compares cuts in instrument units.** The cofactor and logicle
  widths are re-derived from each run's data, which moves every cut on the
  transformed axis (by log(c₂/c₁) for a cofactor change) without moving it on
  the instrument's. The baseline now stores its transforms and each median cut
  is compared on the baseline's scale; older baselines are rebuilt from their
  cofactor.
- **The batch diagnostic and the refusal agree.** `batch_group_confounding.csv`
  computed Cramér's V with a continuity correction and graded it at fixed 0.3,
  0.5 and 0.8, while the refusal uses Cohen's 0.5/√(k − 1); with three batches
  V = 0.40 read "moderate" there and was refused here.
- **Acquisition QC judges the stored values** before gating, instead of
  log10(max(x, 1)), whose kink at 1 is where a compensated channel's negatives
  centre: simulated, 0.22 false flags per channel and a missed shift, against
  none.
- **Explore cluster names.** `Non-classical monocytes (CD14low CD16+)` was CD3−
  CD14− CD16+ with no monocyte marker, which is every CD16+ NK cell and
  neutrophil, and outranked `NK cells`; it now needs HLA-DR (and CD56− where
  measured). `NKT cells` is `NKT-like cells`, as in the template, and the PD-1+
  subsets no longer say "(exhausted)", which one marker cannot show.
- **`--write-config` no longer writes one sample's cuts as fixed cuts.** Each
  marker's cut from the first sample was written under `thresholds:`, the key
  a run applies to every sample, so running with the written config replaced
  every sample's own cut by that one. The cuts are summarised per marker
  (median, range, sources) under `thresholds_derived:`, which no run reads, and
  the file names the transform the run used instead of always "asinh".
- **Counts are read in the sheet's number format.** Count columns had every
  comma made a decimal point, so an exported "1,500" cells/µL read 1.5, and a
  German "1.500" read 1.5 as a number; separators in thousands position are now
  removed by the file's convention (semicolon files: points between thousands).
  `wbc_per_ul` is read the same way, and values outside 100–200,000 cells/µL
  are named in a warning, since a haemogram's 10³/µL (6.5) makes every
  concentration a thousandth of the truth.
- **`--subsample rare` is weighted back where shares are reported.** Cluster
  sizes, purity and label capture in the gate–cluster agreement, subcluster
  occupancy, medians and Cliff's delta, the density figures (`umap_density*.png`)
  and the population shares in the key of `umap_populations.png` now carry the
  cells' sampling weights; they described the density-reweighted draw, not the
  cells.
- **Two files with one sample id no longer overwrite each other.** Without a
  sheet, ids come from keywords or a well-like file prefix, and files sharing
  one ("A01 x ...", "A01 y ...") replaced each other with no message;
  they now fall back to the file name, and a sheet giving two files one id
  stops the run.
- **A `--peer-cuts` replacement is recorded on its own row.** Where a control
  tube's rows came first, the replacement was written onto another sample's or
  marker's row of `thresholds_used.csv` (scoring used the right cut).
- **Controls and staining-QC failures are kept out of the remaining
  cohort-wide estimates**: the spreading report (which took the first eight
  tubes), the threshold drift tests and the baseline comparison (the threshold
  table now carries `is_control` and `qc_status`), and the CLR's zero
  replacement.
- **Blind explore names its clusters against real cuts.** Without
  `--maybe-learn` every marker was called against its pooled median, which
  calls half of all cells positive by construction, so a marker on 5% of cells
  read about 50% positive in clusters that do not carry it. Each sample's cut is
  now placed on its own explore cells by the declared run's density rule; no
  declared output is read. Scored against the whole-blood cohort's manual gating, the share
  of cells in clusters named B cells, CD8 T cells and classical monocytes
  moved from a median 3–6 points off to 0.5–1.3 points off. Its debris call
  now uses each file's CD45 debris reference, as the declared gate does: the
  2-means split of cluster medians it used cut through CD45-dim cells on the
  PBMC files (a node at CD45 2.42 dropped beside nodes at 2.71 kept);
  the whole-blood cohort keeps the same cells.
- **The cluster-agreement check sees the unlabelled cells.** Without `--other`
  the "Other CD45+" cells were dropped from the figure copy of the embedding,
  and the unsupervised clustering and its agreement with the gates, and the
  external-label gates, read that copy: a cluster of cells the specification
  does not describe, which the check exists to report, could not appear. They
  now read every embedded cell; on the whole-blood cohort a 520-cell cluster, two thirds
  unlabelled, is reported as undescribed.
- `--explore-only` honours `--transform logicle`; it always built arcsinh.
- **Five figure descriptions in `report.html` described another figure or a
  comparison the figure does not draw.** `recon_diagnostics.png` and
  `gating_qc.png` had each other's content (the second is the one with every
  cut on its distribution); `frequency_uncertainty.png` claimed a counting
  uncertainty it does not draw; `umap_multigraph_overlay.png` was called a
  neighbour graph; and `absolute_counts_qc.png`, here and in two vignettes, was
  said to compare the supplied counts with the run's frequencies, when it draws
  the supplied counts alone. Tables and figures the report had no line for now
  have one.
- **Intensity axes name the run's scale.** The recon diagnostics, the marker
  UMAPs, the multigraph overlay, the phenotype heatmap, the marker-state and
  timepoint intensity figures and the threshold-drift figure said "asinh" or
  "arcsinh units" whatever the transform; under `--transform logicle` their
  values are logicle values. They now carry the transform's own label, as
  `gating_qc.png` already did.
- **The threshold scale check uses passing samples as peers**, as every other
  cohort-wide estimate does; a staining-QC failure is compared against them but
  no longer helps set the peer median. The documentation sent readers to
  `threshold_scale_qc.csv` for each sample's robust *z*; that file summarises
  per marker, and the per-sample `robust_z`, `peer_median` and `scale_outlier`
  are in `thresholds_used.csv`, as the run log said.
- **A learned gating strategy is exported whole or not at all.** Where one
  level could not be expressed on the instrument's scale, the Gating-ML skipped
  that gate and parented the next level on the one above it, so the exported
  child selected a larger population than the one scored; the vertex table had
  the same gap. Such a strategy is now left out of both, with a warning naming
  it.
- **Failures that removed an output now say so.** `--save-umap-model`, the
  spreading report, the FMO agreement, the group tests on `cells_absolute`, the
  compositional concordance, the suggested next config and explore's group
  tests, figures and report could fail without a log line; a failed explore
  figure was also counted as written.
- **`posthoc_tests.csv` says which p-values are already adjusted over pairs.**
  Tukey HSD and Games-Howell refer to the studentized range, which controls
  the error over a population's pairs; Dunn's `p_value` is the unadjusted
  pairwise p. The new column `p_value_adjusted_over_pairs` keeps the three from
  being read as one quantity. The Advanced article described the parametric
  tests as run on arcsine square-root percentages; they run on the logit
  (log concentrations for cells/µL), as `parametric_tests.csv` records.
- **Documentation that pointed at nothing, or quoted the wrong limit.** The
  `--flowjo-export` help named `docs/flowjo_interactive.md`, which never
  existed; help text, the shipped config, the demo data and the package help
  named an Inputs, Output or Gating article and `config` or `statistics`
  vignettes, all since merged into Get started and Advanced, which they now
  name. Get started said batch correction is refused above V = 0.6; the limit
  is Cohen's 0.5/√(k − 1). The shipped config now says that HLA-DR+ NK cells
  whose CD56 clears its cut are counted under "Other CD45+". The About
  article's group-test example labelled all twelve samples one group and
  printed `NULL`, and its account of the threshold fallback left out the tail
  gate that comes before the quantile.
- **`umap_composition.png` adds up.** Its group columns were each
  population's share within that group, which sum down a group and not across
  to the population's share, and its marker grid was the percent of each cell
  type positive (0 to 100 per row), a third unit. Every number is now a percent
  of all embedded cells: the group columns split each share by group, a total
  row gives each group's share of the cells, and each marker tile is the cells
  of that type positive for the marker, with the marker's total beneath.
  `population_composition.csv` gains `pct_of_embedded_<group>`; its
  within-group `pct_<group>` and within-type `pct_pos_<marker>` are unchanged.
- **HLA-DR+ NK cells are NK cells.** The shipped config's NK rule required
  HLA-DR below to keep CD16+ monocytes out, which also excluded activated
  HLA-DR+ NK cells; with Dendritic cells requiring CD56 below they were counted
  under "Other CD45+". An `any_of` member can now be a named set of conditions
  that must all hold, and NK cells are CD56+, or CD16+ without HLA-DR. On the whole-blood cohort
  NK cells rose by a median 0.03 points (at most 0.23), 12 of 19 samples moved
  closer to the manual gating, whose NK HLA-DR+ gate sits inside NK, and no
  other population changed.
- **The explore embedding's UMAP settings are options.** Explore read
  `--explore-neighbors` and `--explore-min-dist`, which were never defined, so
  it always used 30 and 0.1 whatever was asked (the declared run's `--min-dist`
  defaults to 0.3). Both are now options with those defaults, and
  `explore_provenance.csv` records them.
- **`--subsample`, `--p-adjust-display` and `--transform` reject values they
  do not know.** `--subsample Rare` ran the uniform draw while the manifest
  recorded "Rare", and `--explore-only` read any `--transform` other than
  `logicle` as arcsinh; all three now stop the run and name the accepted values.
- **`--rank-ancova` is a group test like the others.** It ran inside the
  confounding diagnostic, so `--no-confounding` (or a failed diagnostic)
  skipped it, and `--no-group-tests` did not.
- **`--no-report` skips only `report.html`**, as documented. It also skipped
  `statistical_methods.csv` and `normality_tests.csv`, which are documented as
  written on every run, and `--explore` and `--split-by-timepoint` when they
  were asked for, without a message.
- **A saved UMAP model projects a later run on the model's own scale.** The
  model stored its feature scaling but not the transform, so a run with a
  re-derived cofactor or logicle width was projected as if its numbers meant
  what the training run's did, while the log called the coordinates
  comparable. The transform is now saved with the model and each feature is
  carried through instrument units onto it first.
- The learned gates' held-out F1 is reported on cells that did not choose the
  penalty; an absolute count labelled by a patient sampled more than once is no
  longer attached to the first visit; a panel with fewer than two embedding
  features skips the embedding instead of stopping the run; the threshold
  table's `cofactor` is NA under logicle.
- Smaller: Tukey HSD pairs are rebuilt from the group levels (a hyphen in a
  group name broke them); tail-gate and quantile bootstrap replicates obey the
  zero-signal floor the reported cut does; with more than 40 markers the
  cofactor is estimated from an evenly spaced subset rather than a random one;
  the learned-gate figures no longer overwrite the functional-marker table that
  `--split-by-timepoint` reads; documentation that called Kruskal-Wallis exact,
  put 24 null tests at a 1-in-5 chance of a false positive (71%), and called
  Spearman on a 0/1 variable the rank-biserial correlation.

## Checked against published practice

Every step of the pipeline was compared with published flow cytometry protocols,
from the FCS file to the statistics, and every departure that changed results
was fixed or, where the fix did not hold up, left with the reason recorded.
Where a change moves results it was scored against the whole-blood cohort's manual
gating (24 whole-blood files, 25,000 events each, 11 populations, the 20
samples that pass staining QC in every version compared) and run beside the
previous release on a cohort of 30 PBMC files, which has no manual
gating. On the whole-blood cohort, against the previous release:

| | previous release | this version |
|---|---|---|
| files passing staining QC | 21 of 24 | 23 of 24 |
| cuts at a fixed quantile (passing files) | 69 | 0 |
| mean Spearman ρ against manual gating | 0.44 | 0.64 |
| median absolute error, median over populations | 0.44 points | 0.45 points |
| worst single-sample error, median over populations | 6.1 points | 2.1 points |

The previous release's largest errors, NK cells 67 points and granulocytes 68
points off the manual count in one sample, are now at most 2.9 and 6.7 points in
any sample, and CD4 and CD8 T cells rank the samples as the manual gating does
(ρ 0.98 and 0.96, from 0.44 and 0.37). The median of the typical error over
populations is about the same (0.45 against 0.44 points): it fell in 9 of the 11
populations and rose most for NK cells, 0.41 to 0.52 points. CD56 shows no
density minimum on CD45+ cells in any sample, the tail gate misses CD56-dim cells
(NK cells a median 0.4 points under the manual count), and the fixed 10% it
replaces happened to sit near the typical NK share. On the PBMC
cohort the previous release placed 410 of 760 cuts at the 90th percentile and
this version none; two CD19 valleys it placed below the negative mode, which
called 82% and 48% of CD45+ cells B cells, are gone. A population can now read
0%, which the fixed 10% never allowed. In 4 samples whose CD45+ cells are 30–85%
low-density granulocytes, CD16's dominant mode is the granulocytes' positive one
and shows no minimum, so the tail gate goes above it (flagged for review) and
the CD16+ monocyte subsets read 0%; cutting those subsets within monocytes
(`parent:`), where CD16's negative is the majority, avoids it. `--peer-cuts`
restored them too but emptied CD4 T cells in 5 samples whose T cells were under
1% of CD45+.

### Reading the files

**Log-amplified data are linearised.** An analog instrument with log amplifiers
stores integer channel numbers on a log scale and declares it in `$PnE`. They
were analysed as stored, an arcsinh laid over a log. Integer channels with
`$PnE f1,f2` are now converted to f2·10^(f1·x/`$PnR`), f2 = 0 read as 1, as
flowCore's own reader does. Floating-point data with a log `$PnE`, which FCS 3.1
does not allow, is used as stored with a warning, and its `$PnR` is not taken as
its range: flowCore's GvHD frames, written back out, carry `$PnR 1024` on values
up to 10,000.

**Margin events are removed.** An event at or beyond the top of a marker or
scatter channel's range has no true value there; flowAI and PeacoQC remove such
events, and they are now removed at reading. They used to be capped at `$PnR`
and kept, which piled identical values at the top of the scale and, where
`$PnR` described another scale entirely (the demo cohort), in the middle of the
data. `margin_events.csv` counts them per file and channel; on 30 spectral files
they were 0.01% to 0.7% of events. `--keep-margin-events` caps instead.
Events below a channel's lower limit by flowAI's rule are counted in the same
table and kept: in compensated data they are mostly cells bright in a channel
that spills into this one, and removing them took such a population from 10.0%
to 8.1% of cells in simulation. On the whole-blood cohort they were a median 5.6% of each file's
events (1.1% to 15%).

**One channel per detector.** Area was chosen per file: a file with area for one
detector and height for the others kept the one area channel and dropped every
height-only marker (flowCore's FACSCalibur example resolved one marker of four).
Each detector now contributes its area channel, or its height where it records
no area, FCS 3.2 `$PnFEATURE` is read where present, and markers taken from
height are named in the log.

**Compensation status is recorded, not assumed.** A file without `$SPILLOVER`
was logged as "already compensated". The keyword's absence says nothing either
way, so the status is now "unknown" unless FCS 3.2 `$PnTYPE` declares the data
unmixed, per file in `margin_events.csv` and in the MIFlowCyt report.
`--spillover` applies a matrix from a CSV in place of the files' own.

**Mass cytometry is refused clearly.** CyTOF files resolved no markers and failed
at the scatter gate with an unrelated message. They are recognised now and the
run stops saying the data are mass cytometry, which this package does not
process.

### Transform and gates

**The cofactor is estimated on cells.** It was estimated over every event, and
debris, two thirds of the events in many files, set the background. It is now
estimated on the scatter-gated single cells; `--cofactor-from-all-events`
restores the old estimate.

**Per-marker cofactors, opt-in.** Detectors differ many-fold in how wide their
negatives are (the 5th percentile of the values below zero ran from 147 to 2,330
on one panel), and a cofactor per channel is the published recommendation.
`--per-marker-cofactor` estimates one per marker from that marker's negative
population, mirrored about zero, so a marker nearly every cell carries is not
scaled by its positive cells. It is not the default. On the whole-blood cohort it ranked samples
no better than the shared cofactor (mean ρ 0.64 for both) with a similar typical
error (0.44 against 0.45 points), but its worst-sample error was larger (3.9
against 2.1 points) and one more file failed staining QC; on the PBMC cohort
it emptied CD4 T cells in 3 of 30 samples and regulatory T cells and NKT cells
in 6 each. Logicle, whose width is fitted per channel (`--transform logicle`),
scored the same as the shared cofactor on the whole-blood cohort (mean ρ 0.65, typical error 0.44
and worst error 2.2 points) with the same extra failure, a file that passes at
5.0% CD45+ against the 5% floor, and emptied regulatory T cells in 4 PBMC
samples against 1. Neither earned the default.

**Logicle's top of scale is the channel's range**, not the brightest event that
happened to be sampled.

**Each sample's live share is reported.** `staining_qc.csv` gains
`pct_live_of_singlets`, and `--min-live-pct` fails samples below an assay's
minimum. There is no default: published guidance excludes low-viability samples
but leaves the number to the assay. A mostly dead sample reads as mostly live,
because the viability cut goes above the dye's tallest mode, which is then the
dead cells; `pct_live_if_dominant_dead` gives the live share for that case where
the dye has a minimum below its dominant mode.

**The singlet gate is one-sided.** Doublets have a low height-to-area ratio, so
the band's upper bound removed singlets for nothing. Two further gating changes
were tried and scored against manual gating, and not kept: dropping the scatter
gate's percentile trims let the extreme SSC tail form a mode of its own and, in
one sample, put the granulocyte cut above every granulocyte; an SSC-H:SSC-A step
removed low-scatter lymphocytes faster than granulocytes, where the SSC ratio is
noisy.

**A marker with no density minimum gets a tail gate, not its 90th percentile.**
The 90th percentile reported exactly 10% positive whatever the sample held. The
cut now sits 3.5 robust standard deviations above the sample's dominant mode
(`tailgate`, flagged for review); a sample with nothing in the tail reports
nothing. A control still takes precedence, and the quantile remains only where
no tail gate can be placed. The rule is the mode plus 3.5 robust standard
deviations, not openCyto's `gate_tail` (which cuts where the density's slope
flattens); the two agree on a normal negative. The spread is the smaller of the
mirrored lower half's MAD and the mode's half-width at half maximum on the cut
side (the half-peak width cytometry uses for a population's spread, with the
kernel's variance removed). The MAD alone took in a second negative hump on
PBMC, where monocytes and lymphocytes carry different background, and on the
PBMC cohort put the CD19 cut beyond every cell in 3 of 30 samples. The cut
always goes above the mode, as openCyto's does unless the analyst names the
other side: a version that cut below any mode lying well above zero signal was
wrong every time it did so on the whole-blood cohort, because granulocyte
autofluorescence and spillover spread put negative modes there too (Vd1 called
positive on 93% of one sample's CD45+ cells, which emptied its CD4 T cells). A
marker most of the parent carries, with no density minimum, therefore needs a
declared cut, a `parent:` in which it separates, or its side declared as
openCyto's `side` argument does: `thresholds: CD127: {tail: lower}`, honoured
under `--adaptive-gates` as well, where it had been ignored. No derived cut sits
below zero signal: a tail gate there is placed at zero signal, and the quantile
fallback is floored too, on the adaptive path as on the default one. On the whole-blood cohort one sample's CD14 cut had been its
90th percentile at −1.27 on the transformed scale, counting cells with no CD14
signal as positive; the previous release shares this. The
viability gate takes its valley only above the live cells' mode: a ripple below
it, exposed once the capped pile was gone, had kept 3% of one sample's singlets
as live.

**A valley must be more than counting noise.** The smoothing left the four bins
at each end of the histogram raw, and a raw end bin of a few events beside an
empty one passed as a separation of relative depth 1, outscoring every real
valley. On one whole-blood sample of 2,956 cells it cut Vd2 below every cell, so CD4
and CD8 T cells, both defined as Vd2-negative, read 0% where the manual gating
has 11% and 9.6%; on the PBMC cohort it called 82% and 48% of two samples'
CD45+ cells B cells. The previous release did both. The smoothing window is now
truncated at the ends. Separately, relative depth alone does not see sample
size, and a dip between noisy bins of a few events passed it: on simulated
single modes of 3,000 events it found a valley in 81 of 150. A valley now also
needs the density to fall significantly from the first peak and rise
significantly to the second, each slope judged against Poisson counting noise at
four scales with a Bonferroni-corrected 5% threshold, as SiZer (Chaudhuri and
Marron 1999) judges a smoothed density's slopes (`noise_alpha`). Testing the
peak and valley heights themselves would not do: they are the largest and
smallest of many noisy bins. On the same simulations false valleys fell to 0 of
150, a flat shoulder of a few events per bin rising into a mode was split in 6
of 150 samples rather than 115, and a population of 5% to 30%, or of 2% when
well separated, was still found. The same end-bin artefact had sent bootstrap
cuts of shallow valleys to the ends of the scale, so `threshold_uncertainty.csv`
overstated their uncertainty.

**Cuts within a parent population.** A population may name a `parent:`, and its
own markers are then cut on the parent's events rather than across every CD45+
cell, recorded in `thresholds_within_parents.csv`. The built-in regulatory T
cell gate uses it: CD25 and CD127 are cut within CD4 T cells.

**`--fmo-sets-cut`** lets a true FMO set positivity even where the sample's
valley sits higher (`fmo_q995_valley_lowered`). Unstained and minus-multiple
tubes never do; their cuts are now described as permissive.

**Ties.** A cut equal to a block of identical values selected nothing under a
strict `>`; it is moved off the block.

### Statistics

- Rank tests are exact, ties included, as coin computes them, instead of the
  normal approximation, which gave p = 0.081 for two separated groups of three
  whose smallest attainable p is 0.100.
- The centred log-ratio is taken over each sample's exclusive labels, which
  partition CD45+, instead of over nested and overlapping populations.
- The parametric tests use the logit instead of the arcsine square root; a
  concentration in cells/uL, which the arcsine clipped above 100, is
  log-transformed.
- Batch alignment maps each study group towards the mean of its batches'
  quantiles, CytoNorm's goal, instead of every cell pooled, which pulled the
  groups together; correction is refused above Cohen's large association
  rather than V = 0.6; `--batch-method cytonorm` says it is not the CytoNorm
  package.
- Bead calibration is matched to the samples by detector, so a bead file
  without stain names calibrates something.
- A sample whose `sample_type` is not whole blood gets no dual-platform
  concentration.

### Embedding, export, reporting

- UMAP and clustering scale each marker by its percentile range rather than
  median/MAD, which inflated mostly-negative markers' backgrounds; no scaling
  under logicle or per-marker cofactors.
- Explore mode draws its cells from the scatter and singlet gates, so debris and
  doublets are gone before clustering.
- Gating-ML gates are written on the scale they were fitted on, through
  `fasinh` and `logicle` transformations, and declare the compensation that was
  applied; they had been declared uncompensated. Each dimension is named by the
  files' `$PnN`, as Gating-ML requires; it had been the marker symbol, which no
  FCS file holds as a column name, so a conformant reader could not apply the
  file. A run compensated with `--spillover` writes that matrix into the file as
  a Gating-ML `spectrumMatrix` and references it, its compensated dimensions
  named by their markers as fluorochromes; it had declared `FCS`, which tells a
  reader to apply each file's own matrix instead. The logicle coordinates are
  divided by M, not M + A, which differ once A > 0. Checked with flowUtils:
  each file validates against the ISAC Gating-ML 2.0 schemas and, applied to a
  simulated flowFrame, counts exactly the events computed directly. Applying an
  `FCS` file needs flowCore 2.25 (Bioconductor devel) or its one-line fix;
  flowCore 2.18 to 2.22 stop on a `$SPILLOVER` keyword held as a matrix under R
  4.2 or later. The image installs flowCore 2.18.0 with that fix
  (`inst/scripts/patch_flowcore.R`, recorded as `cyRAVENPatch` in flowCore's
  DESCRIPTION); cyRAVEN's own analysis never reaches the function, so no result
  changes. The Dockerfile now lists the package versions the image actually
  installs.
- `--single-stains` computes the published spillover spreading matrix from
  single-stain controls, and `spreading_pairs.csv` gains `trend_rho`, a screen
  for compensation and unmixing errors. A negative trend on a pair whose
  receiver is wider at a given source level is reported as `trend_unresolved`,
  since truncation at the receiver's cut produces one from spreading alone.
- The MIFlowCyt report fills its transform table, describes the current gates
  and asks for the data deposition.
- The demo files declare a linear scale and a range that matches their values,
  and the demo specification no longer repeats `CD45: above`.

## Control tubes are kept out of every cohort-wide estimate

A declared control is gated like a sample, but it is not one of the cohort.
Three places counted it as one, and on the 30-sample PBMC cohort each of
them changed cuts in markers the control had nothing to do with.

**The transform.** The pooled arcsinh cofactor and the pooled logicle
parameters were estimated from an evenly spaced subset of every file in the
panel, controls included. Adding a minus-multiple tube and a full-stain tube
moved the cofactor from 261 to 326, which rescales every marker in every sample
and moved 373 cuts outside the twelve markers the tube controls. Declared
controls are now left out of the estimate (`transform_samples()`), unless a
panel holds nothing else.

**The peer cuts.** `--peer-cuts` and `--auto-fix-gates` replace a cut the sample
could not support with the median of the other samples' cuts; the control
tubes' own cuts were among those peers. So was the peer comparison behind
`threshold_scale_qc.csv`. Both pools are now the cohort's samples only.

**The unstained reference.** Every tube declared `is_control = TRUE` was eligible to be its panel's unstained
reference, whose 99.5th percentile sets the cut for every unimodal marker. A
declared control is not necessarily unstained: an FMO or minus-multiple tube is
declared to keep it out of the statistics, and is stained for everything it does
not leave out.

On the 30-sample PBMC cohort with its minus-multiple tube, that tube became the
reference for the whole panel and set the cuts for CD3, CD8 and NKG2D in 25
samples, CD56 and CD16 in 22, and CD19, Vd1, Vd2 and BTN3A1/2/3 in 12 to 16:
182 thresholds taken from the top of a stained distribution. An earlier run on
the same tubes had escaped it only because the tubes' panel fingerprint differed
from the samples', so the reference applied to the tubes alone; widening
`--panel-optional-markers` merged them into the samples' panel.

A declared control is now the reference only if it is not named in an `fmo_for`
column and its own CD45 gate finds no stained population, the same test that
calls a biological sample stained. A tube refused as the reference keeps its
other roles: an FMO still anchors the markers it leaves out. Each refusal is
logged and appended to that tube's verdict in `staining_qc.csv`.

## MFI, composition, and a numbered, searchable, lighter report

All on by default, in declared runs and in explore mode, with no flag to ask for
them.

**Median fluorescence intensity, as a table and two figures.**
`population_mfi_summary.csv` gives, per population and marker, the median over
donors of each sample's median intensity, in instrument units with its
interquartile range, overall and per study group, beside the median percent
positive. Donors are the replicates, so the donor with the most events does not
set the value. The median is taken on the analysis scale and inverted through the
run's own transform; every transform is monotone, so this is the median in
instrument units exactly, not an approximation. `population_marker_mfi.csv` gains
the same per-sample value as a new `mfi` column beside `median_asinh`.

- `population_mfi_heatmap.png` prints the value in every tile and colours it on
  the analysis scale rescaled per marker between its 1st and 99th percentile, as
  CATALYST's expression heatmaps do. A bar beside each row gives the population's
  median share of CD45+ cells.
- `population_mfi_dotplot.png` follows Seurat's DotPlot: dot size is the percent
  above the sample's own threshold, colour the scaled intensity. A large pale dot
  is a uniformly dim population, a small dark one a bright minority.
- `population_mfi_heatmap_by_group.png` puts the study groups side by side on one
  colour scale.

**The composition of the embedding.** `umap_composition.png` draws the shared
UMAP with a legend that says what each colour is: the population's name, its
defining markers from the specification, a bar of its share of the embedded
cells, and its share within each study group. `population_composition.csv` has
the same numbers with the spread across donors. Each embedded cell carries its
most specific label, so the shares sum to 100, unlike
`population_frequencies.csv`, where the gates overlap. The catch-all is part of
the composition and is drawn in its own colour beneath the populations.

To the right of the legend, on the same rows, a grid gives the percent of each
cell type above its own sample's threshold for every marker the panel
thresholds, not only the markers the UMAP was built on; the table carries the
same numbers as `pct_pos_<marker>` columns. Where the sheet has a `timepoint`
column, `umap_composition_<timepoint>.png` repeats the figure for each visit on
the pooled map's axes and in its row order, a population absent at a visit
reading 0%, and `population_composition_by_timepoint.csv` holds the tables.

**Explore mode writes the same.** `explore_cluster_mfi.csv` with
`explore_cluster_mfi_heatmap.png`, `explore_cluster_mfi_dotplot.png` and a by-group
heatmap; `explore_cluster_composition.csv` with `explore_umap_composition.png`,
whose legend gives each cluster's matched immune subset and measured phenotype.

**Every section, figure and table is numbered.** Sections are numbered once they
are in reading order, so the numbers have no gaps whichever sections a run
writes; figures and tables are numbered within their section (4.1, 4.2, ...) on
their tabs, captions and contents entries. Descriptions that point to another
section say its number, or say that this run did not write it. The explore
report's hand-written "2b." titles are gone for the same numbering.

**A search bar at the top of both reports.** It finds sections, figures and
tables by their titles, names and descriptions, tables by their column names,
and tables by the values in their rows: a search for `CD4` lists every table
with a CD4 row, and opening one shows it already filtered. Press `/` or Ctrl+K
to start typing, the arrow keys to move, Enter to open. Every figure now
carries a one-line description under it, which is what the search matches when
a reader types what they are looking for rather than a file name.

**The report is half the size, and opens quickly.** Every figure was embedded
twice, once for the view and once in its download link: the PBMC cohort's
report was 222 MB, of which 110 MB was the second copy. The link now reads the
image when it is clicked. Figures are decoded only when their tab is opened,
not all at load, and a section off screen is not laid out until it scrolls into
view. `--report-images link` writes a report of a few megabytes that references
the PNGs beside it instead of carrying them, for reading results in place;
the default still embeds, so the report can be moved on its own.

**The report works on a phone.** Below 900px the contents list is a drawer
behind a button in the search bar, figures size to the screen, and the table
controls wrap.

**Explore mode no longer stops when the total cell cap applies.** When the
per-sample draws added up to more than `--explore-max-cells` (or `--max-cells`
for the declared embedding), the plan was rescaled with `pmax(1L, ...)`, which
drops the sample names every caller looks the draws up by. Every lookup then
failed, and explore mode ended with "subscript out of bounds" -- on the
35-sample demonstration cohort, which reaches explore's default cap of 150,000
cells, it never ran. The names are kept now, and a sample the plan leaves out
because it has no events is skipped rather than looked up.

## Fixes found by running cyRAVEN beside cyCONDOR

These came out of analysing one 24-sample whole-blood cohort with both tools,
at cyCONDOR's settings: 25,000 events per file and a logicle transform.

- **Values above a channel's declared range are capped on reading.** Files
  stored as floats can hold values far above their `$PnR`. That cohort declared
  262,144 and stored up to 6.8e8 in 0.3% of events of most channels. Under
  `--transform logicle` one such value set the top of the scale, every real
  event landed within a few hundredths of zero, and the gates were noise: 6 of
  24 samples failed staining QC, and explore mode's QC gate gave up. Every
  channel is capped, as flowCore, FlowJo and cyCONDOR cap it; a channel with
  more than 1% of its events over is also named in a warning, so a wrong `$PnR`
  is still seen. arcsinh runs were not affected by the scale; they now read the
  same capped values.
- **No gate is placed below zero signal.** A marker with few positive cells,
  such as Vd1, has no real density minimum, and the small bump compensated
  events form below zero scored as one. The cut landed under the negative peak:
  87% of CD45+ cells were "Vd1+", and every population defined as Vd1-, including
  CD4 and CD8 T cells, came out near 0%. A cut at or below the transformed value
  of zero is now rejected, in the default rule, in `--adaptive-gates` and in the
  uncertainty resampling.
- **The scatter and CD45 gates no longer cut through cells.** Both took the
  deepest density valley. In whole blood the deepest FSC valley can be a
  near-empty gap between two groups of cells, and the deepest CD45 valley the
  one between CD45-dim granulocytes and CD45-bright lymphocytes, so in 4 of 21
  samples the granulocytes were removed before any population was scored. Both
  gates now take the lowest qualifying valley (`density_valley(prefer =
  "lowest")`, which also needs 1% of events below the cut). And when a CD45 cut
  would still leave more than 10% of its parent between it and the CD45-negative
  reference measured on the tube's own debris, the cut is replaced by that
  reference and its source recorded as `debris_reference`. Granulocytes now
  agree with clustering in every sample (Spearman 0.93, largest difference 8.8
  points).
- **One small sample no longer shrinks the UMAP.** The embedding drew the
  smallest sample's count from every sample. One sample with 393 CD45+ cells cut
  a map that could hold 59,000 cells down to 5,895. The level is now the lower
  quartile of the per-sample counts, and `--no-equalise` embeds every gated cell.
- **No per-marker scaling of logicle data before the UMAP.** Logicle already
  puts every channel on one scale; dividing by each marker's spread multiplied
  the noise of mostly negative markers. On 40,000 cells embedded identically
  otherwise, unscaled data kept 97.0% of each cell's nearest neighbours in its
  own cluster against 94.8% scaled. `--umap-scale` chooses; `auto` keeps
  median/MAD scaling for arcsinh runs, so they are unchanged.
- **`gating_qc.png` is readable.** Each curve is scaled to its own panel instead
  of sharing a row's axis with the tallest marker, the axis names the scale
  actually used (it said asinh under logicle), and one page per sample is
  written into `gating_qc/`.
- **Labels in `gating_qc.png` stay inside their panel.** A cut in the right half
  of a panel had its label written to the right of the line and clipped at the
  panel edge ("p", "peer_median (REVI"); it is now written on the left.
- **`--write-template` no longer repeats CD45 in every population.** Populations
  are scored inside the CD45+ parent gate already, and a second CD45 cut inside
  it splits CD45-dim granulocytes from bright lymphocytes.
- **`umap_populations.png`**: one large population UMAP with the names on the
  map, beside the six-panel overview.
- **Every legend sits to the right of its figure.**
- **`--peer-cuts` takes a cut the sample cannot place from the other samples.**
  A population or functional-block marker with no density minimum in one sample
  got a cut at a fixed quantile or from the tail rule, however clearly the other
  samples separated it. Where most samples of the panel found a minimum, a
  sample without one now takes the median of those minima; where most found
  none, only a fallback, or a tail cut far from the others, takes the median of
  their cuts. `source` reads `peer_median`, the original stays in
  `derived_threshold`, and each change is a row of `gate_adjustments.csv`.
  `--auto-fix-gates` implies it. Against the lab's manual gating of a 24-sample
  whole-blood cohort, the largest single-sample errors fell from 14.2 to 2.8
  points for CD4 T cells and from 4.8 to 1.7 for B cells. On 30 PBMC
  files it repaired the side-scatter and CD14 cuts that had put four samples'
  granulocyte counts 21 to 45 points from clustering.
- **Explore's QC gate judges SOM nodes, not merged clusters.** The gate drops
  the coarse clusters whose median CD45 falls in the low group of a 2-means
  split. A merged cluster can join debris to CD45-dim cells that border it: on 30
  PBMC files, low-density granulocytes and debris fell into one cluster of
  72% of all events, and 43% of the CD45+ events were dropped with it. Whether
  that happened depended on the seed (56% to 86% of CD45+ events kept over three
  seeds). The same rule applied to the 100 SOM nodes keeps 86% of CD45+ events
  and under 3% of CD45- events at every seed. `explore_qc_clusters.csv` now has
  one row per node, with the merged cluster it belongs to.
- **Explore's equalising follows the declared UMAP:** the lower quartile of the
  per-sample counts instead of the smallest sample.
- **Paired tests keep every pair they can.** With three or more conditions,
  each Wilcoxon against the reference used only donors seen at every condition.
  In a cohort sampled at d0, d3 and d7, 10 patients had d0 and d3 but
  only 7 all three, so 3 of the 10 d3 pairs were dropped. Each comparison now
  uses every donor seen at both of its conditions, and only the Friedman
  omnibus requires all of them.
- **Logicle runs with `--panel-optional-markers` no longer stop.** The logicle
  parameters were derived for the markers of the first file only, and a marker
  absent from any pooled file stopped the run with "subscript out of bounds".
  Each marker is now pooled from the files that carry it.
- **`config_cohorts.yaml`:** NK cells must be HLA-DR- and CD14-, and the two
  CD16+ monocyte subsets HLA-DR+ with low side scatter (non-classical also
  CD56-), as in standard gating. CD16+ NK cells had been counted as
  non-classical monocytes, at a median 2.2% of CD45+ cells where manual gating
  found 0.3%.
- **`config_cohorts.yaml`:** granulocytes must be HLA-DR-. Monocytes with high
  side scatter otherwise passed the side-scatter rule: 2,859 CD14-high,
  HLA-DR-high cells were counted as granulocytes on the whole-blood cohort.
- **`config_cohorts.yaml`:** granulocytes are defined by side scatter, CD3- and
  CD19-, without CD45, CD14 or CD16. The CD45, CD14 and CD16 conditions each split a dim population from
  a bright one, granulocytes were the dim one every time, and they were scored at
  a median 1.5% of CD45+ cells where clustering found 59%. NK cells and
  non-classical monocytes now require `SSC-A: below`, so CD16+ neutrophils are
  not counted as either.

## Every declared population is drawn

Four figures kept only the most abundant populations and dropped the rest
without saying so: per-patient trajectories and absolute against share (12),
marker intensity by timepoint (8), and the clinical landscape (the first six
clinical variables). Ranked by abundance, the rarest went first, which on a
PBMC panel meant Vd2 T cells, NK cells and NKT cells, and every laboratory
value listed after the sixth clinical column. Declared runs now draw everything
they were asked for. Explore mode keeps its cap of 12 on absolute against share,
because it can produce dozens of clusters, and now passes it explicitly.

Marker intensity by timepoint now wraps at eight populations per row. In one
row, fifteen populations made a 28-inch figure.

## Every cell type, per timepoint

`population_ratios_by_timepoint.png` shows only the ratios the config declares,
usually CD4 to CD8. The new `population_ratios_by_cell_type_by_timepoint.png`
shows every population as a share of CD45+, one panel per cell type, with the
visits on the x axis. It carries no test, because the visits are the same
patients, and it is written whether or not `--no-group-tests` is set.

## Long category names get a legend

In `clinical_<variable>.png`, the categories of a categorical variable were
written under every panel. Organism names are long, so on a microbiology column
they overprinted into an unreadable band. When the labels cannot fit, each
category now gets a colour and is named once in a shared legend, with the number
of samples it holds. Short levels such as `d0`/`d3`/`d7` or `Yes`/`No` keep
their axis labels.

Categorical colours past the sixth now continue in hues the base palette does
not use. The old extension started with a pink close to the sixth colour, so a
seventh category was hard to tell apart from the sixth.

A category now keeps one colour across every figure. Colours used to be
assigned from whichever categories a figure contained, so a visit missing one
organism shifted every colour after it: Klebsiella was purple on the pooled
microbiology figure and red on day 7. The per-visit figures now carry the whole
cohort's categories and build the palette from those, so the pooled figure,
each visit's figure and the clinical landscape strip agree.

The clinical landscape is now sized for its keys as well as its tiles. With
eleven clinical variables the column of keys grew past the top of the figure
and cut off the first one's title.

## Two flags for the first run: `--demo` and `--write-template`

`--demo DIR` writes the demonstration cohort, 35 FCS files with a sample sheet
and a config, and `--write-template FILE` writes the annotated config template.
Neither needs `--dir`, and both exit after writing. They replace typing a path
inside the image (`/opt/cyraven/src/inst/scripts/demo_data.R`), which was the
longest command in the quick start. `write_config_template()` refuses to
overwrite an existing file, so it cannot clobber an edited config. The same
two steps are `write_demo_cohort()` and `write_config_template()` from R.

## Figure titles name the timepoint

The ratio and functional-marker figures drawn by visit were titled "by group".
They now say "by timepoint".

## Corrections from a read-through of the front pages

- Windows instructions now say to use Git Bash or WSL with `MSYS_NO_PATHCONV=1`,
  or in PowerShell to end continued lines with a backtick. The commands use
  `\` continuations, which PowerShell does not accept.
- "Frequencies sum to 100%" was wrong for a panel whose populations overlap.
  They are shares of CD45+ cells, which is the constraint that matters.
- The statistics rule now says the sample is the unit and names the pairing
  flags, `--paired-column` and `--condition-column`, for several samples from
  one donor.
- The feature table names `--correct-batch` and `--export-gates`, which it had
  folded into other flags.
- The arcsinh transform is described as spreading the dim end and compressing
  the bright end, not as separating positive from negative cells; explore mode
  is described as screening debris and dead cells rather than using every
  event.
- Get started walked through the same first-run commands three times; once in
  full and once as a summary remain.
- The config template no longer turns on a batch column by default. It named
  `batch`, which `--write-samples` does not write, so a newcomer following the
  documented steps exactly got a `--check` problem they had not caused. Found
  by running the documented path from an empty folder; after the two edits the
  documentation asks for, `--check` now reports no problems.

## A comparison-table correction

The table comparing cyRAVEN with other tools marked FlowSOM and CATALYST as
finding the cluster count from the data. FlowSOM is given the count, and
CATALYST computes metaclusterings up to a maximum and leaves the choice of k to
the user; only Phenograph, and cyCONDOR through it, determines the count. The
table is corrected, and restructured into three columns so it fits a phone.

## The site and the manual, redesigned for small screens

The README, the site home page and the start of Get started lead with a
four-command quick start and a diagram of what happens to the data. Repeated
passages and overclaims were removed.

Every code block on the site, commands, R examples, printed output, YAML and
CSV, now fits a 390-pixel phone screen. A layout check of all nine pages at
that width finds no page that scrolls sideways, no code box wider than the
screen and no table that has to scroll. Shell commands are one option per line;
R examples are reflowed with their evaluated results unchanged; printed R
output wraps at 44 characters. The prose was swept for overstatement and
filler, and every double hyphen used as a dash was rewritten.

The site and the PDF follow the design of the author's portfolio site:
Bricolage Grotesque for text, IBM Plex Mono for code, ink on a fine-grained
paper ground, the logo orange for links and buttons and a navy second colour,
in light and dark themes. The home page opens like the portfolio's, with the
name and a one-line summary on the left and the logo large on the right, or
above the name on a phone. The fonts are served from the site itself. The
stylesheet is written for phones first: tables wrap and scroll inside their own
box instead of pushing the page sideways, and the source link and repeated logo
are hidden on small screens.

The PDF manual is A4 in two columns, with 7.7pt body text in Bricolage
Grotesque, about the size of 9pt Times. It is 65 pages instead of 181. A table
or figure that fits a column stays in it, kept with its heading; wider tables
and wide strip figures span both columns. It is set on the site's paper colour
with white code blocks, uses the site's syntax colours, ragged right text, a
title page laid out like the home page, a two-column contents page, and numbers
chapters only, so every heading reads as it does on the site. Code is never
hyphenated. No line runs past its column by more than a quarter of a point
(under 0.1 mm). The PDF build also had a bug that left an empty heading level
and numbered sections 1.0.1; fixed.

## A control is checked before it is trusted

Minus-one and minus-multiple controls now go through `control_cut()`, which
places the cut and can refuse the control outright. Two failure modes were
found on real minus-multiple data and both raise thresholds and delete
populations.

**A far quantile can leave the negative population.** The 99.5th percentile is
the edge of the negative only when the control contains nothing else. On one
tube, a channel sat at 1.0 at the 95th percentile and 5.6 at the 99.5th: about
one percent of bright events, and a cut among them that was higher than the
full stain's own 99th percentile, so no sample would have had a positive cell
in that channel. The cut is now also placed from the negative mode and the
spread of the half below it, which a bright tail cannot move, and the lower of
the two is used. A Gaussian negative gives the quantile, so a clean control
behaves exactly as before.

**A control that is brighter than the sample is not a minus control.** Of twelve
channels declared on one tube, five were no dimmer than the full stain and one
was brighter at every quantile. Comparing the two negative modes, in units of
the sample's own robust spread, catches it. A refused control is written to
`controls_refused.csv` with its reason and the threshold falls back to the
sample's own data.

## A control now helps where the data gave nothing

`--adaptive-gates` previously refused a control whenever its own selector had
fallen back to a quantile of the parent, so the weakest cuts in a run were the
ones left without independent support. The control is now used there, which is
what a bare `control_q995`, `fmo_q995` or `fmm_q995` source has always meant. A
control still cannot argue a cut downwards: its negative is at most as wide as
the sample's, so a sample whose own density puts the boundary higher has seen
something the control cannot.

## The FMO agreement table compared the control against itself

Where a control replaced a cut, `threshold` in `thresholds_used.csv` *is* the
control's cut, and `fmo_agreement.csv` subtracted the two and reported a
distance of zero. Every substituted row therefore read as perfect agreement,
which is the one thing the table exists to test. `thresholds_used.csv` now
carries `derived_threshold` and `derived_source` wherever a control won, and the
agreement table compares against those; `applied_threshold` records what the run
actually used.

## Controls are gated like the samples they control

A control was subset to `single_cells` while the sample it was compared against
was subset to `cd45_pos`, so the reference carried dead cells and CD45 negatives
that the sample's distribution no longer contained. Both are now taken at
`cd45_pos`. On the data this was found with the effect was under 0.1 transformed
units, because the CD45 gate removed little from those tubes; on a tube with
more debris it would not be.

## The documentation is six chapters read in order

Fifteen articles became six, and the navbar lists them in the order they are
meant to be read rather than grouping them into two dropdown menus.

| Chapter | Absorbed |
|---|---|
| About cyRAVEN | the ten stages, and why explore mode is built the way it is |
| About flow cytometry | the background article, unchanged |
| Get started | the first run, the inputs, the gating specification, every option |
| Advanced | explore mode, the diagnostics, every output file, the statistics, cyCONDOR |
| Gallery | the worked example |
| Limitations | the caveats and the excluded methods |

Two dropdown menus hid the order, and the order is the argument: each chapter
assumes the one before it. A reader landing on the diagnostics page had no way to
tell it came after the gating specification and before the statistics.

**No prose was dropped.** The merge was checked line by line against the fifteen
sources: every content line appears in the new chapters. The only removals are
the old "Where to go next" list, which pointed at pages that no longer exist, and
two `opts_chunk` lines replaced so the chunks that evaluate still evaluate under
a chapter whose default is not to.

Each former article is now a section with its own heading, so the numbered
subsections those pages refer to in their own prose (`section 6`, `§4`) keep
their numbering and gain a named parent. Every internal link was rewritten to the
chapter and the anchor, rather than to the top of a chapter thousands of lines
long, and every link and anchor in the repository was checked to resolve.

The PDF manual follows the same six chapters.

## `--write-config` needs `--outdir`, and now says so

Deriving the parameters means reading the files, so the early stages run and
write their QC output. Without `--outdir` the flag stopped with `cannot open the
connection` and the documentation did not mention it. `--write-samples` and
`--write-sample-map` are unaffected: both return before the pipeline starts.

## R CMD check is clean again

Three warnings, each enough to fail the build on its own.

`R/total-counts.R` carried a literal multiplication sign. Package R code has to
be ASCII, so it is written `\u00d7` now; it still matches a spreadsheet header
that spells the multiplier either way.

`man/` had not been regenerated since the last release, which left six exported
functions undocumented and five help files describing argument lists their
functions no longer had. Regenerating also documented `autofix` and
`patient_of`, added the 71 help files the internal functions were missing, and
sorted NAMESPACE. The set of exports is unchanged.

Four roxygen blocks wrote a numeric range as `[0, 100]`, which roxygen markdown
reads as a link. Written as code spans they are ranges again.

The NSE columns the per-timepoint figures plot are declared alongside the rest,
so `R CMD check` stops reporting them as undefined globals.

## The report navigates better on a long run

Three changes to `report.html` and `explore_report.html`, which share their
stylesheet and behaviour.

**The sidebar resizes.** It indexes every section, figure and table, so its
entries are the longest strings in the document and the fixed 268px width
ellipsised many of them. Drag the divider, or focus it and use the arrow keys.
The width is clamped between 180px and 620px, so the sidebar can neither vanish
nor crowd out what it indexes, and it is remembered per report. A report opened
where browser storage is unavailable falls back to the default width rather than
failing.

**A back-to-top button** appears at the bottom right once the reader is a screen
and a half down. It sits below the lightbox in the stacking order, so it cannot
float over an opened figure, and it honours `prefers-reduced-motion` for both its
own transition and the scroll.

**The reading-order note above the first section is gone.** It told the reader to
work top to bottom because each section can invalidate the ones after it. The
section order already says that, the sections themselves repeat it where it
matters, and the note appeared on every report whether or not anyone needed it.
The equivalent note on a failed run is kept: that one says something the layout
does not, which is that a section missing from the report did not run rather than
finding nothing.

## `explore_findings.csv` was reporting the opposite of what it found

The table exists to name the clusters no declared population covers. The list of
labels it treated as unlabelled was written out by hand and did not contain
`Other CD45+` -- the name this package itself assigns to cells inside the parent
gate that match no definition. So `pct_unlabelled` was **0 for every cluster**
and every verdict read "covered by the declared specification", including
clusters that were 100% remainder, on runs whose specification described under a
tenth of the cells. `spec_gaps.csv` inherited the same answer and told the next
run there was nothing to fix.

`is_catch_all_label()` is now the one definition, shared with the scoring step
that assigns the label. It matches the assigned name and the conventional
spellings, and deliberately does not match a real population that merely starts
with the same letters (`Otherwise odd cells`).

## What each unsupervised cluster corresponds to

`explore_cluster_identity.png` and its CSV: clusters as rows, declared
populations as columns, grouped by the population each cluster best matches.

The match is scored by **F1**, not by the largest overlap. A cluster of 500 cells
holding 300 CD4 T cells has CD4 as its plurality even when those are 5% of all
the CD4 T cells in the run -- the label describes the cluster, but the cluster
does not describe the label. F1 is high only when both hold, and precision and
recall are written beside it so a disagreement is legible. After Weber &
Robinson, Cytometry A 2016;89:1084-1096.

The catch-all is ranked apart and keeps its own column: a cluster at or above 70%
remainder is reported as **undescribed** rather than named after whichever
lineage owns the largest slice of what is left. A cluster more than half
remainder is never called confident, however clean its F1.

## Immune subsets, attached to explore clusters

`explore_cluster_subsets.csv` names each cluster from its own marker profile --
activated, exhausted and homing T cell subsets, NK CD56 bright/dim, HLA-DR low
and CD38+ monocytes, and the rest that a given panel can express. The subsets a
panel can define are a property of the panel, so only definitions whose every
marker is present are proposed, and the canonical groups it cannot reach are
named in the log with the markers they would need.

Deliberately **not** added to the declared specification. Appending them there
re-scores every cell, changes every frequency and legend, takes `marker_state`
from 275 panels to 1,275, and asks a circular question of a subset named after
the marker that defines it. The annotation attaches to the cluster, never to the
cell, and no declared output changes.

`score_populations()` gains a `bright` direction -- the band above the
intermediate one -- because CD56 bright is the upper mode of a bimodal positive
population and `above` would have returned the whole NK gate under a narrower
name.

## `--split-by-timepoint`

Writes the whole figure set once per timepoint into `by_timepoint/<level>/`.
The embedding, the thresholds and the statistics are **not** recomputed per
visit: only the rows drawn are restricted, so a position on one visit's UMAP is
the same position on another's. Running the pipeline separately per visit would
have produced three incomparable embeddings.

## Batch confounding is checked against every design variable

`batch_group_confounding.csv` tested batch against `--group-column` alone. On a
repeated-measures study the timepoint is the primary comparison, and a cohort
whose small batches each fall at one visit is confounded exactly where it
matters. One row per variable now, worst first, and the log warns from Cramér's
V ≥ 0.3 rather than only at the "no correction is safe" threshold.

## `marker_state` is bounded

It draws one panel per population × marker pair, so its cost is the product of
two numbers that grow independently. `max_panels` (default 400) drops
populations rarest-first -- on abundance alone, before any test is read, whole
populations rather than individual pairs -- and names what it dropped. This is a
size bound, not selection by result: truncating by p-value remains ruled out.

## Figures separated by timepoint, and read in execution order

Per-timepoint twins of the functional-marker, population-ratio,
absolute-vs-share and marker-grid figures now sit beside their pooled versions
in the report instead of falling through to the catch-all. Report sections are
ordered by the step that produced them, with provenance first and unsupervised
discovery ahead of the declared analysis it should be read against. Figures and
tables are separate tab strips within each section.

`clinical_landscape` orders its columns by timepoint then study group rather
than by a severity score -- ordering columns by a measurement guarantees a
gradient that reads as a result. `marker_state` groups its panels by cell type.
`batch_diagnostic` draws one embedding per timepoint, which is what separates a
batch that sits apart in the embedding from a batch acquired at one visit.


## `--auto-fix-gates` acts on a gate the data did not support

A hierarchy gate whose threshold came from `quantile_fallback` has its retention
decided by the constant `fallback_q = 0.90`, not by the data -- and the direction
of the comparison decides which artefact you get:

```
live_cells   live <- parent & x <  threshold     keeps exactly 90%
cd45_pos     cd45 <- live   & x >  threshold     keeps exactly 10%
```

One constant, two opposite meanings. On the cohort that surfaced this,
`live_cells` was 90.00% of its parent in 12 of 12 samples -- range 90.00 to
90.00 -- and on the extended cohort 19 of 20.

Under the flag such a gate is **skipped** and its parent carried through, on the
grounds that a density minimum is absent when the data show one population
rather than two, and that choosing any quantile then fabricates a boundary the
data do not contain. `gate_adjustments.csv` names every gate changed, with the
threshold that was not applied and why. Opt-in, because it changes every count
in an affected file.

Population markers are deliberately untouched: a quantile fallback on CD19 is a
poor threshold, but "no threshold" does not mean "every cell is a B cell".

## `explore_suggested_spec.yaml` is a file you can actually run

It was written in `pos`/`neg`. No parser in this package reads either word --
`score_populations()` takes `above`/`below`. So the file whose header invites
you to curate it and pass it to `--config` could never have been run, and doing
so reported every population UNAVAILABLE without raising an error. Now emitted
in the vocabulary the parser takes, and the test asserts that what is written
parses **and scores**, rather than matching a string.

## `suggested_config_next_run.yaml`, assembled rather than described

Under `--explore --maybe-learn`, `spec_gaps.csv` already said which clusters no
declared population covered. Acting on it meant finding each cluster in the
suggested spec and pasting it into the config by hand. The declared
specification plus a draft entry per uncovered cluster is now written directly,
in the config's own format, panel-qualified so `k9` in two panels cannot merge.
It is a draft and nothing in the run that writes it uses it.

## A scaled-median cluster heatmap, beside the fraction-positive one

`explore_cluster_median_heatmap*.png` shows how bright each cluster is for each
marker relative to the other clusters, hierarchically ordered on both axes. The
existing heatmap shows the share of each cluster above that sample's own
threshold. They answer different questions and disagree usefully: where
thresholds are weak a cluster can read uniformly negative on the first and be
cleanly separated on the second, and that difference is a statement about the
gate rather than the cells. The median view needs no threshold, so it is the one
that compares against a tool with no gating step.

Every change below is additive or a bug fix. Verified rather than asserted: the
reference cohort's run was repeated with this tree and compared to the recorded
output file by file. **All 83 figures and `cells_umap.csv` are byte-identical**;
the only differences are the run timestamp and, where the specification itself
was changed to use `any_of`, the bookkeeping column `u_n_terms_missing` on the
rows that disjunction covers. No frequency, uncertainty or embedding moved.

## External total cell counts lift the compositional constraint

Every abundance this package reported was a share of the events acquired, and
shares sum to 100. That constraint is not a rounding detail: it means a
frequency table cannot, even in principle, distinguish one population expanding
from every other population contracting, because the composition is identical
either way. `stats-compositional.R` already said so in its own header -- the
centred log-ratio fixes the geometry of the test and not this -- and the only
escape was `wbc_per_ul`, which is keyed by patient and therefore cannot change
between that patient's timepoints.

In severe infection that gap is the whole finding. The characteristic result is a global
lymphopenia rather than a redistribution between subsets, and a share cannot
represent it.

* `--total-counts` takes one measured total cell yield per **acquisition**
  (a PBMC yield, a haemocytometer count) as `.xlsx`, `.csv` or `.tsv`. Wide
  layouts blocked by timepoint are read directly, so the sheet does not have to
  be reshaped by hand: a block-label row, then a `Patient` header beside a count
  header such as `PBMC count x 10^6`, repeated across the sheet.
* The multiplier is read from the count header. Where none is stated the values
  are taken at face value and a NOTE names the header it looked at, because
  guessing silently between "count" and "count x 10^6" is wrong by six orders of
  magnitude in a table that still looks internally consistent.
* The join is on `patient_id` **and** `timepoint`. A yield belongs to one draw,
  so a patient's d0 and d7 totals cannot collapse onto each other, and an
  unlabelled yield facing several acquisitions is reported unmatched rather than
  broadcast across them.
* Explore mode gains `cells_absolute` beside `pct_of_gated` in
  `explore_cluster_abundance.csv`, a second test in
  `explore_cluster_stats_absolute.csv`, and
  `explore_cluster_count_concordance.csv`, which names the clusters that move on
  cell number but not on share -- the case a frequency table cannot express -- and
  the reverse, which is a redistribution at constant size.
* `explore_total_counts_qc.png` is drawn whenever a total is supplied, on a log
  axis, and is meant to be read first: everything derived inherits those totals'
  errors, and a yield in the wrong unit lands decades off the median there while
  staying invisible in the derived table.
* Shares are never overwritten. The derived numbers are dual-platform -- one
  measurement from this run multiplied by one from an instrument it never saw --
  and the published interlaboratory CVs for that route are roughly 20-33%
  against 10-16% for single-platform bead counting. `count_basis` records the
  route on every table carrying them.

## `--explore-only` resolves the grouping it was given

`--explore-only` returns before the declared run assembles `group_of`, so a run
that named a perfectly good `--group-column` found its clusters and then tested
nothing on them, silently. The grouping is now resolved on that path using the
same order the declared run uses (patient table first, sample map second), so
the two cannot disagree about where the group lives.

## `--explore-cells-per-sample` now bounds memory, not just output size

Explore transformed **every event in a file** and let the caller subset the
result afterwards, so the cell cap limited how large the output was and not the
peak memory reached producing it. Under `--max-events-per-file 0` a single
4-million-event acquisition materialises a 4e6 x 24 double matrix, roughly
770 MB, before one cell is discarded -- on top of the declared run's own event
matrices, still resident. The symptom was a container killed with SIGKILL
partway through explore on a run whose declared half had completed comfortably,
and lowering the cap did not help, because the cap was never what governed it.

`explore_matrix()` takes a `rows` argument and transforms only the drawn events.
The change is exact, not an approximation: every transform `make_transform()`
returns is elementwise with parameters fixed at construction, so
`transform(x)[i]` and `transform(x[i])` are the same numbers, and the draw is
taken with the same seed over the same event count either way. Asserted with
`identical()` rather than `all.equal()` in `test-explore-matrix-rows.R`, so a
transform that later derives a parameter from its input fails the test instead
of silently changing results.

## `--total-counts` reaches the declared analysis, not only explore

The flag was accepted on the declared path, loaded the sheet, wrote
`total_counts.csv` -- and then did nothing with it, because the load sat several
hundred lines below the point where `population_frequencies.csv` is written. A
flag that produces one bookkeeping file and no derived number is worse than one
that is refused.

The load now happens before the frequency table is written, so the declared run
gains `cells_absolute` beside `pct_of_cd45_pos`, plus
`group_comparison_stats_absolute*.csv`, `total_counts_qc*.png` and
`absolute_vs_share*.png`. Everything stays gated behind the flag, so a run
without it writes exactly what it always did.

`fig_absolute_vs_share()` now resolves its share column (`pct_of_gated` for
explore, `pct_of_cd45_pos` for the declared run) instead of hard-coding one, and
titles itself "Populations" or "Explore clusters" from the row names rather than
calling a curated gate a cluster.

## `--check` no longer tells you to break a working configuration

`--check` and `--list-channels` reported any specification name containing a
hyphen, slash or space as "spelled the way the run CANNOT match", and instructed
the user to rewrite `TCR-Vd1` as `TCR.Vd1` and `HLA-DR` as `HLA.DR`. The
comparison was the wrong way round, and following the advice would have produced
the failure the message warns about: every population using those markers
reported UNAVAILABLE, with no error raised.

The run matches marker symbols **verbatim**. `score_populations()` compares the
specification against `colnames(tmat)`, and `pipeline.R` sets those from
`names(rd$marker_cols)` -- the resolved `$PnS` symbols, hyphens intact.
`make.names()` is applied nowhere on the run path; it occurred only inside the
check itself.

Established against a reference run rather than by reading: a configuration
declaring `TCR-Vd1: above` scores 10,783 Vd1 T cells, which is impossible if the
hyphenated form matched nothing.

The check now flags the opposite and genuinely broken case -- a name written in
R's syntactic form -- and names the exact string to copy instead. On the cohort
that surfaced this it turned one spurious PROBLEM into "every named marker is
present" plus the note that actually mattered: `TCR-Vd1` and `TCR-Vd2` are
present in some files but not all.

## The count figures cannot move an embedding

`geom_jitter()` draws from the RNG, and `run_cyraven()` seeds once so every
later draw -- the embedding's cell selection, the clustering, the bootstraps --
comes from that one stream. A figure that spends draws therefore shifts
everything after it: on a two-panel explore run, drawing panel 1's figure
re-rolled panel 2's embedding, so a run with `--total-counts` would no longer
match one without it.

The jitter is now `position_jitter(seed = 42)`, which is both reproducible and
evaluated in a temporary RNG state, and both figures are drawn inside
`without_spending_draws()`, which saves and restores `.Random.seed` the way
`clin_boot_ci()` and `run_flowsom()` already do. Verified rather than asserted:
the stream is identical either side of the call.

## A multi-panel explore report no longer drops the count section

`explore_report.html` looked its files up by exact name, and a run resolving to
more than one panel suffixes every one of them (`..._panel_1.csv`). The new
absolute-count section was gated on such a lookup and therefore vanished from
the report on exactly the runs carrying the most output. It now matches on the
stem, so tagged and untagged names both resolve.

The existing sections still use the exact-name lookup and so still show no
tables on a multi-panel run. That is unchanged behaviour and is left alone here
rather than altered as a side effect of an unrelated addition.

## `--no-group-tests` reaches explore mode

It is documented as skipping every between-group test and was applied only to
the declared path. Explore's cluster tests are the same test on a different
partition of the same cells, and are just as unsupportable when the donors run
out, so the flag now suppresses those too.

## Explore mode, the statistics catalogue and the input format

Explore mode, the statistics catalogue and the input format, together with
parametric tests beside the rank tests, a feasibility check before either, the
channel control that stops a cohort splitting into panels, per-marker UMAPs,
parallel reading, and one fix for a failure that was silent and severe.

Nothing an earlier pre-release produced is renamed or removed, with the single
deliberate exception in "A sample that fails staining QC is no longer assumed to
be a control" below. That one changes numbers, because the numbers it changes
were wrong.

## Clinical variables are analysed instead of only carried

`read_samplesheet()` recognises a fixed list of subject attributes, `patient_id`,
`sex`, `age_years`, `height_cm`, `weight_kg`, `infection_focus`, `cohort`,
`wbc_per_ul`, and carried everything else as a "study column", usable only to
*group* samples. A SOFA score cannot group anything and a 28-day survival flag
grouped as a cohort loses the fact that it is an outcome, so those columns were
read, written into the manifest, and never analysed.

* `--clinical-columns` (or `samples: clinical_columns:` in the config) names any
  sheet column as a clinical variable in its own right. Both metadata tables are
  searched, because the sheet's own columns end up split between them.
* The test follows the variable's type: Spearman for numeric, Wilcoxon with
  Cliff's delta for two levels, Kruskal-Wallis with epsilon-squared for more.
  Multiplicity is corrected within each variable, not across all of them.
* Every signed effect carries a 95% percentile bootstrap interval. On ten patients
  most intervals span zero, and that is the finding rather than a shortcoming of
  the figure.
* `stats_clinical_association()`, `fig_clinical_heatmap()`,
  `fig_clinical_detail()`, `fig_clinical_forest()`,
  `fig_clinical_correlogram()`, `fig_clinical_landscape()` and
  `fig_clinical_trajectory()` are exported.
* `fig_clinical_correlogram()` shows the clinical variables against **each
  other**. Correcting within each variable assumes they are separate questions;
  where two of them describe one gradient, a population associated with both is
  one finding counted twice, and nothing else in a run would show that.
* This is association and not survival analysis. A 28-day flag is tested as the
  two-group comparison it is, and no time-to-event model is fitted, because the
  sheet carries no follow-up time.

## Between-group differences, all populations on one figure

* `group_differences.png` (`fig_group_volcano()`): Cliff's delta against -log10 p,
  one point per population. `group_comparison.png` is the figure for reading one
  population carefully; this is the one for deciding which to read.
* It draws the smallest p-value the design can reach. A rank-sum test has
  `choose(n1 + n2, n1)` rank arrangements under the null, so nothing below
  `2 / choose(n1 + n2, n1)` is attainable, 0.016 at 4 against 5. Where that floor
  sits above 0.05, an empty upper region of the figure is a property of the design
  and the figure now says so.
* `population_trajectories.png`: with `--paired-column` and
  `--condition-column`, one line per patient across the conditions with the median
  over them, coloured by the first two-level clinical column. A box per timepoint
  averages away the direction each patient moves, which is usually the signal.

## Report and figure fixes

* Every table in `report.html` is its own toggle, closed, with a one-line
  description of what it holds. A section with a dozen tables of several hundred
  rows no longer separates its figures by yards of scrollable grid, and table
  bodies are built on first open rather than all at load.
* `populations_by_batch.png` has a key. `facet_wrap` draws x-axis labels on the
  bottom panel of each column only, so on a three-row grid two thirds of the
  panels had coloured boxes with nothing naming them.
* Categorical strata with exactly two levels are drawn blue and amber rather than
  green and red. Levels arrive alphabetically, so a survival flag came out "no"
  green and "yes" red, a value judgement the wrong way round, asserted by the
  palette rather than by anything in the data.
* The pooled marker UMAP in `marker_umaps_by_group/` gets the same border and grey
  strip as the split ones, from the same code path.
* `paired_comparison_stats.csv`, `covariate_adjusted_stats.csv` and
  `subcluster_marker_shifts.csv` are named by the between-group section instead of
  reaching the catch-all, whose purpose is to be empty.
* Captions on figures whose canvas is sized from the data are wrapped to that
  canvas. A caption is drawn at one size with no wrapping of its own, so a line
  longer than the canvas was silently clipped.
* The licence in the documentation sidebar links to the full text. pkgdown prints
  the `License` field verbatim, and `GPL (>= 3)` is not one of the abbreviations it
  autolinks, so the site named a licence and gave no way to read it.

## A sample that fails staining QC is no longer assumed to be a control

* `staining_verdict()` reads an **absent** `is_control` column as "might be a
  control", because only `is_control = FALSE` positively asserts that a file is
  a biological sample. On a sheet without that column, any sample whose CD45
  gate found no density minimum was promoted to the unstained reference for its
  whole panel.
* Every threshold in that panel then came from the 99.5th percentile of that one
  sample. When it was really a stained sample, every cut landed at the top of a
  real distribution and every population collapsed. Measured on a real cohort:
  T cells at 0.034% of CD45+ against 4.4% once corrected, with no error raised
  and no warning printed. The frequency table looked like a finding.
* A control is now believed only when the sheet declares one. Absence of
  evidence is not evidence of an unstained tube, and a cohort with no controls
  is the ordinary case.
* When samples would have been promoted, the run now names them, says they are
  being treated as failed samples instead, and points at both remedies.
* `--discover-controls` restores the previous behaviour.
* Where a control reference IS used, the log now states that every threshold in
  the panel is a 99.5th percentile of it, and what a wrong reference looks like
  in `thresholds_used.csv`.
* If you have results from an earlier version on a cohort with no declared
  control, check `thresholds_used.csv`. A `source` of `control_q995` on most
  markers means those frequencies came from this failure and should be re-run.

## Knowing what to write in the config

* `--list-channels` prints one row per acquisition parameter: index, `$PnN`,
  `$PnS`, and the symbol the run resolves it to, which is the name a population
  specification has to use. On a spectral panel those differ, because `$PnS`
  reads `CD45 : SparkUV-387 - Area` and the run uses `CD45`. Reads headers only.
* It reads every file rather than the first, and reports whether they all carry
  the same panel, naming the markers that differ.

## A channel that splits the cohort

* `--ignore-channels` drops named channels before anything else, including
  before the panel fingerprint.
* This matters more than it sounds. The fingerprint is the set of resolved
  marker names, so a channel present in some files and absent in others makes
  them separate panels, each with its own cofactor, embedding and thresholds.
  Autofluorescence channels from spectral unmixing do this routinely: they are
  not stains, and how many are written depends on the sample. Twelve comparable
  files can become seven panels of one or two files each.
* Names match whole and case-insensitively; a name containing `*` is a glob, so
  `[AF color*` catches all of them and `CD16` does not catch `CD161`.

## Testing what is testable

* `design_feasibility.csv` is written whenever a group column resolves. One row
  per group with `n_samples`, `n_donors`, `will_be_tested`, `valid_unpaired` and
  a reason.
* It catches two failures that are otherwise invisible. A group below the
  minimum is skipped silently, and a skipped comparison is indistinguishable
  from one that ran and found nothing. Worse, a donor contributing to more than
  one group makes an unpaired test treat repeated measures as independent, and
  that test runs and produces a well-formed p-value answering a question nobody
  asked.
* `--no-group-tests` keeps the grouping and skips the between-group tests.
  Figures stay split and coloured by group and every per-sample quantity is
  still reported. For a cohort worth describing but too small, or too
  confounded, to test. Diagnostics are unaffected.
* `--min-group-n` exposes the minimum group size, which was fixed at 3.

## The t-test and ANOVA, with their assumptions attached

* `parametric_tests.csv` holds Welch's t-test and Student's t-test for two
  groups, Welch's ANOVA and the classical one-way ANOVA for more, with Cohen's
  *d* and eta squared.
* `posthoc_tests.csv` holds Games-Howell, Tukey HSD and Dunn for every pair.
* All of it is computed on arcsine square root transformed percentages, the
  standard variance-stabilising transform for proportion data, and both scales
  are reported because a difference in arcsine units is uninterpretable.
* Every row carries `shapiro_p`, `brown_forsythe_p` and a `recommended` column.
  Normality is tested on within-group residuals rather than pooled values, which
  are bimodal whenever the groups genuinely differ.
* These sit beside the rank tests and never replace them. No existing table
  changes. `--no-parametric` turns them off.

## Figures are written on white, not on transparency

* Every figure now carries an opaque white background. `ggsave()` takes its
  background from the theme, and the theme left `plot.background` unset, so PNGs
  were written RGBA with a transparent ground. **Measured on one run: 11 of 20
  figures.**
* That is fine inside a white report and unreadable anywhere else. Expand a
  figure in a dark viewer, or drop it on a dark slide, and black axis text sits
  on whatever is behind it.
* Set in three places: `safe_ggsave()`, which every one of the 43 figure writes
  passes through; `theme_cyto()`, so the plot object itself carries a white
  ground however it is rendered; and the raw `png()` device the multigraph
  overlay draws on, which does not go through `ggsave()` at all. A caller
  passing its own `bg` still wins.

## Legends sit top-left on the large multi-panel figures

* `functional_markers.png`, `population_frequencies.png`,
  `population_ratios.png`, `group_comparison.png`, `marker_state.png` and
  `umap_multigraph_overlay.png` put their key at the top left instead of the
  right.
* patchwork collects the guide once for a whole composition and centres it
  vertically on the right. On a tall grid that is thousands of pixels from the
  top: `functional_markers.png` runs to 26 panels and six thousand pixels, so
  finding out what a colour means meant scrolling away from the panels and back.
* **This did not work on the first attempt, and the figures shipped with the key
  still on the right.** Setting `legend.position` on a panel has no effect once
  `guides = "collect"` lifts the guide out of that panel: the guide is drawn
  against the composition, which falls back to its own default. The position has
  to be set on the patchwork theme, and now is.
* `umap_multigraph_overlay.png` had a second, worse form of the same problem.
  Its cluster key was built with `ncol = 1`, so a twelve-cluster cohort stacked
  twelve rows into the height reserved for the UMAP row and **collapsed those
  panels to a sliver**. The key now flows across in rows of six, and the row's
  height grows with it.
* `threshold_drift.png` also moves to a top-left key. An earlier note here said
  it kept a right-hand one "for the same reason" as the UMAP figures; that was
  wrong, because it is a facet grid whose height grows with the marker count and
  not a single panel.
* **The standalone UMAP figures are unchanged.** They are single panels where
  the key already sits beside what it describes.
* Captions on those grids are wrapped to the figure's own width. The line naming
  the groups reached 205 characters on a three-cohort study and was silently
  clipped mid-name at the canvas edge.

## Group colours are separated hues, and no two groups share one

* Study, cohort and timepoint groups take green, red, purple, amber, blue, pink
  in that order, with green anchoring the reference. Each is roughly a sixth of
  the colour wheel from the last.
* **A fourth group used to be drawn in the reference's green.** The palette held
  three colours and was recycled with `rep_len()`, so with four or more groups
  two of them came out identical, with nothing said about it. Past the palette
  the run now generates additional hues instead of repeating. The same bug and
  the same fix applied to the multigraph overlay, where overlaid curves sharing
  a colour are unreadable rather than merely ambiguous.
* Small non-study category sets no longer get red, orange and yellow. Those are
  the first three entries of the population palette, which is ordered by hue, so
  taking the first *n* handed two or three categories three neighbouring
  colours: the hardest triple to separate at bar-chart size and nearly identical
  under red-green colour vision deficiency. Up to six categories the picks are
  now spread across the palette instead.
* `fig_group_comparison()` passes the reference it resolved rather than relying
  on the global default, so a figure's colours no longer depend on what an
  earlier call happened to leave set.

## Long panel keys no longer overrun the panel beside them

* A panel's key is its y-axis title, and a y-axis title is rotated, so the space
  it has is the panel's height rather than its width. Population names fit. The
  keys `functional_markers.png` uses are `block: population, marker`, reaching
  60 characters, and they ran out of the panel onto the neighbour's axis numbers
  and tag letter.
* Long titles now wrap onto two or three lines, with the left margin growing to
  match, so the tag letters stay legible. Short titles are untouched, so
  `population_frequencies.png` and `population_ratios.png` are unchanged.
* Lines are balanced rather than wrapped at a fixed width: wrapping a
  47-character title at 30 leaves one full line and a stub, which reads badly
  rotated.

## A full-size UMAP for every marker

* `marker_umaps_by_group/` holds full-size UMAPs per marker, written by every
  run. `umap_<marker>.png` pools every sample, and
  `umap_<marker>_by_<category>.png` is written beside it for **every category
  present**, not only the one named by `--group-column`.
* Naming a group column decides what is tested. It says nothing about what is
  worth seeing, and a cohort usually carries several categories: timepoint,
  infection focus, phenotype, sex. Before this, a run grouped by timepoint drew
  a single merged panel for infection focus even though the column was in the
  sheet and already panelled on `umap_overview.png`, and an ungrouped run drew
  no split at all.
* Pooled and split are both kept, because they answer different questions.
  Splitting asks whether a marker sits differently between categories; pooling
  asks where the marker is at all, which no split figure can show, because each
  facet holds only a subset of the cells.
* What is never faceted: numeric columns, which would give one panel per
  distinct value; identifiers such as `sample_id` and `patient_id`, which are
  not categories and would multiply the folder by the donor count; and
  single-level columns, since one facet is not a comparison. Past four
  categories the extras are named in the log rather than dropped silently, and
  `--group-column` moves one to the front.
* Neither existing figure covers this. `umap_markers.png` colours by intensity
  but pools the groups and shrinks each marker into a grid cell.
  `umap_overview_by_group.png` splits by group but colours by population or
  covariate, never by intensity. "Is this marker brighter, or somewhere else,
  in one group" needs both at once.
* Within one file the colour scale is shared across the facets and clipped to
  the 1st-99th percentile of the cells drawn, so a colour difference between two
  panels is a real intensity difference. It is not shared between files, for the
  reason `fig_marker_grid()` gives.
* `--no-marker-group-umaps` turns it off. Two PNGs per marker on a grouped run is
  a folder you may not want on a panel of forty.

## Batch correction per cell type, not per file

* `--batch-method cluster` fits one alignment map per marker **per cell type**
  instead of one per marker over the whole file. `cytonorm` is accepted as a
  synonym, because that is the name the method is known by. `quantile`, the
  whole-file map, stays the default and is unchanged.
* Why it matters: a detector shift moves a bright population and a dim one by
  different amounts, so a single map fitted to the pooled distribution
  over-corrects one and under-corrects the other. A per-file map also moves with
  the biology, so it can remove the difference it was meant to preserve.
* It is fitted in two stages, and the second stage is not optional. Clustering
  the raw matrix lets a large batch shift become the dominant variance, so the
  clusters turn out to be the batches, every cluster holds one batch and the
  correction silently does almost nothing. Measured on a synthetic three-batch
  shift: per-cluster alignment fitted that way left a mean between-batch gap of
  1.296 against whole-file alignment's 0.003. Fitting the clustering on a
  whole-file-aligned copy and the per-cluster maps on the original values brings
  it to 0.014, while leaving the true between-cell-type separation at 3.996
  against a true 3.994, where whole-file alignment inflates it to 4.078.
* `--batch-cluster-k` sets the number of cell types, default 10.
* No new dependency. The clustering reuses `run_unsupervised_clusters()`, which
  is already seeded, already stream-safe, and already falls back to a built-in
  SOM when FlowSOM is absent.
* **The Cramer's V refusal is evaluated before the method is consulted.** Both
  methods are refused on identical evidence, and `--force-batch-correction`
  remains the only way past. A better alignment algorithm does not make a
  confounded design correctable.
* `batch_correction.csv` is new. The decision was previously held in memory and
  never written, so no output said whether a correction had run, which method
  fitted it, or why it was refused. Written whenever `--correct-batch` is set,
  including on a refusal.

## `--list-channels` now names the fix, not just the symptom

* When files carry different panels, it reports which channels vary and, where
  the cause is mechanical, prints the exact `--ignore-channels` pattern that
  merges the cohort.
* Two causes are detected: autofluorescence and unmixing artefacts, which are
  not stains and whose count varies per acquisition, and a real marker present
  in a minority of files. Anything else is reported as a genuine panel
  difference and left alone, because that is a decision about the experiment.
* This was previously something you had to know to look for. A fragmented cohort
  raises no error: every file loads and every table is written, while each panel
  quietly gets its own cofactor, thresholds and embedding.

## Speed

* `--read-threads N` reads N files at once. Reading is the slowest stage on a large
  cohort and files are independent, so this scales close to linearly. Peak
  memory scales with it too, since each worker holds one expression matrix.
* Everything after reading stays sequential, because cofactors, thresholds and
  the embedding are derived across samples from a seeded generator that has to
  be consumed in one order for a run to reproduce. Results do not depend on the
  thread count.

## Fixes

* A UMAP marker panel whose marker is constant over the cells drawn no longer
  fails the run. The 1st and 99th percentile came back equal, the colour scale
  was zero width, ggplot collapsed its two identical breaks into one while both
  labels remained, and the run died with "`breaks` and `labels` have different
  lengths" after most of its output had been written.
* `--paired-column` without `--condition-column` was documented as sufficient in
  places. It is not, and never was: the pipeline logs `paired test skipped` and
  writes no paired output.

## Explore mode

* `--explore` runs unsupervised discovery over **every eligible channel** --
  scatter and viability included. ignoring the population specification and the
  parent gate. It is what the declared path structurally cannot do: find a
  population nobody declared, and look outside the parent gate.
* Everything it writes lands in `<outdir>/explore/`, including its own
  self-contained `explore_report.html`. No existing output changes. That is
  verified rather than asserted: the demonstration cohort is run with and
  without the flag and every top-level deliverable compared byte-for-byte.
* `--explore-only` needs no specification at all. `--dir` is the whole input.
  For a panel you have not written a config for yet.
* A cluster-level quality gate, the one the unsupervised family uses: cluster
  coarsely, then judge whole clusters by their marker profile, so no per-event
  cutoff is invented. Calls debris, dead and saturated, and records the basis
  for each in `explore_qc_clusters.csv`.
* Cells are equalised per sample after the gate, so a faceted panel's density
  is comparable between groups rather than reflecting group size.
* `explore_suggested_spec.yaml` turns the clusters into a draft specification to
  curate and run back through the supervised path.

## `--maybe-learn`

* The only thing that lets the two analyses see each other, and it is off by
  default. An explore run that used the declared thresholds is no longer a blind
  unsupervised run, and a check on a specification has to be independent of the
  specification to be worth anything.
* With it, the declared run lends explore its per-sample thresholds, so a
  cluster gets a phenotype measured against each sample's own cut --
  `CD19+ HLA-DR+ CD3-`, with a percentage behind every call. instead of one
  read off a colour scale. Its staining QC verdicts and its batch/group
  confounding verdict travel too, the latter into the cluster statistics, so a
  q-value cannot be read without it.
* In the other direction, explore writes `spec_gaps.csv`: declared populations
  spanning several clusters, and clusters no population covers. The first is the
  one worth the flag. a population whose total is flat while a subset inside it
  moves is invisible to any amount of testing on the declared table.

## The statistics catalogue

* `statistical_methods.csv`, on every run, names every commonly reported method
  in the immunophenotyping and cytometry literature. Student's and Welch's *t*,
  one-way and two-way ANOVA with Tukey, repeated measures, Mann-Whitney,
  Kruskal-Wallis with Dunn, chi-squared, Bonferroni, and diffcyt's edgeR,
  limma-voom and GLMM. and says whether this run computed it and why.
* `normality_tests.csv` is the evidence for the choice: Shapiro-Wilk per
  population per group, Brown-Forsythe for equal variances across groups. Its
  `interpretation` column states the thing a p-value alone hides. that
  Shapiro-Wilk on 4 to 10 donors has almost no power, so a non-significant
  result is not evidence of normality, which is itself the argument for the
  rank tests.
* What deliberately does not happen: running every test and reporting all the
  p-values. At these group sizes that is p-hacking with extra steps.

## Input format and the run report

Two changes to how a run is specified and how its result is read, and a version
number that says the interface is now settled. Every option, output file, column
name and value that 0.4.0 produced is produced identically; nothing is renamed
and nothing is removed.

## One CSV and one YAML

* A run needed up to three tables: a sample map keyed by filename, a patient
  table keyed by patient identifier, and an absolute-count export keyed by
  whichever of the two the counting instrument happened to write. Each is a
  different shape with a different key, and the joins between them are where
  cohorts get mislabelled: a patient present in one and absent from another
  produces no error, only an empty covariate panel or a silently dropped count.
* `--samples` takes one sheet with a row per acquired file, carrying every fact
  about that file: what it is, whose it is, which group and batch it belongs to,
  and any externally measured counts in `count.<Population>` columns. One key,
  one file, no joins. `--config` continues to carry the analysis. Between them
  the two files specify a run completely, and the config's new `samples:` section
  can name which column is the group and which the batch so that no further flag
  is needed.
* The split is deliberate. Anything varying per sample belongs in the CSV;
  anything that is one decision for the whole study belongs in the YAML. Putting
  an analysis choice in the CSV would repeat it on every row and invite the rows
  to disagree about it.
* The sheet is a different way to supply the same facts, not a different
  analysis. The reader splits it into the same three structures the pipeline
  always consumed and applies the same coercions by calling the same code:
  `normalise_patient_columns()` was factored out of `load_patient_table()` so the
  two routes cannot diverge in how they parse a date or translate a value. The
  claim is measured rather than asserted: one study run both ways produced 31 of
  31 tables and 22 of 22 figures byte-identical.
* `--sample-map`, `--patient-table` and `--absolute-counts` still work exactly as
  before and are not deprecated. They cannot be combined with `--samples`,
  because two sources of truth for one fact is what the format removes.
* One hazard the three-file shape did not have. A subject attribute is a property
  of a patient, but the sheet has a row per FILE, so a patient with several
  acquisitions repeats it. Two rows can therefore disagree about that patient's
  sex. A reader taking the first value would silently pick one, so
  `read_samplesheet()` reports every disagreement as
  `subject / column: value vs value` and stops. A blank is not a disagreement and
  is filled from the rows that carry a value.
* `--write-samples` writes a sheet covering every file in the input directory,
  with the filename-derived identifiers filled in. Identifiers are never inferred
  from plate order at run time: a wrong guess mislabels a patient and nothing
  downstream reveals it, so a file the sheet does not cover is a fatal error.
* Annotated templates ship as `inst/examples/samples_template.csv` and
  `inst/examples/analysis_template.yaml`.

## Validation before the run rather than during it

* `--check` reads FCS headers and the two input files, reports what the run would
  do, and exits without analysing anything. It names every marker resolved from
  the files, every specification entry matching none of them, whether the sheet
  covers every file, the levels of the group column and their sizes, the number
  of batches, and the study variables available.
* Everything it catches was already knowable before the first event was read, and
  was already being reported: partway through a run that costs many minutes on a
  real cohort. A marker name not matching `$PnS` exactly is the most common cause
  of an empty frequency table, and it was surfacing after the reading stage
  rather than before it.
* It reads keyword blocks rather than event matrices, so it costs seconds
  regardless of cohort size.

## The report is one self-contained file

* `report.html` embedded nothing. It referenced the figures beside it, so moving
  it produced a page of broken images, and a result that cannot survive being
  moved is not a record.
* Every figure is now embedded at full resolution and every table in full. The
  file references nothing, loads no font or script from a network, and works from
  a `file://` path. It can be attached to an email, put in a supplement or
  archived on its own.
* Base64 encoding is written out in `R/base64.R` rather than taken from a
  package: the CRAN options would each add a dependency to an import list that is
  deliberately short and a container image that is pinned, for fifteen lines with
  no edge cases beyond padding. It is vectorised over the raw vector, because a
  per-byte loop over a 6 MB PNG is minutes in R.
* Sections are collapsible, with a sidebar indexing every section, figure and
  table. Figures share one display box whatever their native aspect ratio, zoom
  on click with keyboard control, and download at full resolution from the same
  bytes that are already embedded, so nothing is stored twice. Tables are
  searchable, sortable by column, shown 10, 50, 100 or all rows, and export to
  CSV exactly as filtered and sorted.
* Tables are carried as JSON and rendered in the browser rather than written as
  markup. Over pre-rendered rows the export would re-parse the DOM and the search
  would hide rather than filter; carrying the data means all three operations
  read one array, so what is exported is what was filtered.
* Section headings state what the section reports rather than posing a question,
  and each carries a description of what its figures and tables show and how to
  read them.
* No output can be silently omitted. The named sections put files in reading
  order; anything a section does not name is collected under "Further outputs"
  rather than dropped. A table above 8 MB is named with its row count instead of
  being embedded, which in practice means only the per-cell exports, whose row
  count is the number of cells; the limit is
  `options(cyRAVEN.report_table_max_mb = )`.
* The file is large, tens of megabytes on a full run, and its size is logged.
  That is the cost of self-containment and is stated rather than discovered.

## A failed run explains itself

* A run that failed left the outputs written before it stopped, a manifest marked
  `failed`, and an R error on stderr that whoever opens the results directory
  afterwards may never have seen. Reconstructing what happened meant reading a
  stack trace out of a container log.
* A failed run now writes `report.html` too, with the diagnosis first: what
  stopped it, which stage it reached, the log leading up to that point, what the
  message means in the vocabulary of the analysis rather than of R, and the
  specific next action. Everything produced before the failure is embedded below
  it, because the partial output is usually where the evidence is: a
  `gating_qc.png` written before the failure often shows the cause directly.
* Twelve failure modes carry an interpretation, including a sheet that does not
  cover every file, subject rows that disagree, a path that does not exist inside
  the container, memory exhaustion, an absent optional package, and a marker name
  that resolves to nothing. "Subscript out of bounds" is not a useful thing to
  tell a cytometrist; "the specification names a marker this panel does not
  contain" is the same fact in terms they can act on.
* The report is written by the entry point rather than by an exit handler,
  because an exit handler cannot see the condition that ended the call and
  "something failed" is not a diagnosis. The original error is re-raised
  immediately afterwards, so the exit status and the message a caller sees are
  unchanged, and a failure inside the reporting cannot replace the real error
  with one about reporting.
* The run log is now kept in a bounded in-memory buffer as well as being written
  to stderr, which is what lets the report show what the run was doing when it
  stopped.

## Documentation

* New Inputs article covering both routes, every reserved column, the count
  columns, the config sections, the templates, and the errors the format can
  raise with what each means.
* The Get started article is organised by use case, each with the full command
  sequence: a first run on a new cohort, the full analysis, a cohort that must
  fit in memory, comparing against an accepted baseline, and driving it from R.
* The diagnostics article opens with `--check`, since every other check in it
  applies to a run that has already happened.
* README, the options reference and the output article all
  document the new flags, the report's behaviour and the failure report.
# cyRAVEN 0.4.0

Seven additions, completing the feature backlog in `dev/TODO.md`. Every file the
previous version wrote is still written with the same name, the same columns and
the same values, verified by running both versions on the same cohort and
comparing byte for byte: 34 of 35 outputs identical, none lost, and the one that
differs is `miflowcyt.md`, differing only in its own generation timestamp.

## Height-only acquisitions

* The reading stage kept area channels only, because a marker recorded as both
  area and height would otherwise be counted twice in the embedding. Applied to a
  file that records height and no area, which older instruments and several
  clinical archives do, that rule resolved zero markers. The run then failed
  several stages later with every population reported UNAVAILABLE, which points
  at the specification rather than at the panel.
* `read_fcs_resolved()` now falls back to pulse height when a file contains no
  area channel, and says so. The rule exists to avoid double-weighting a marker
  that appears twice; where nothing appears twice there is nothing to avoid. The
  substitution is announced rather than silent because height understates a
  bright wide event, so thresholds derived from such a file are not
  interchangeable with those from an area acquisition of the same panel.
* The scatter gate is defined on area and stops without it, so a height channel
  now stands in there too. That alone would have made `derive_singlet_band()`
  divide a channel by itself: a ratio identically one, a MAD of zero, a band of
  zero width, and every event discarded. The singlet gate now requires FSC-H and
  FSC-A to be distinct columns and skips with a log line when they are not.

## Demonstration cohort

* The worked example now uses the graft-versus-host disease dataset distributed
  with flowCore (Brinkman et al. 2007, Biol Blood Marrow Transplant 13:691),
  replacing two CytoTrol control acquisitions partitioned into pseudo-samples
  with randomised group labels.
* The previous cohort could demonstrate calibration and nothing else: its groups
  were randomised, so the correct answer was always that nothing differs, and its
  panel carried neither CD45 nor a viability dye. The replacement has five
  patients, seven visits as genuine acquisition batches, a real clinical contrast
  between GvHD grades, CD45 in the panel, a Time channel, and 2,205 to 66,105
  events per file.
* It requires no download. The data ship inside a package cyRAVEN already depends
  on, so the example is reproducible offline and cannot break when a repository
  moves or a certificate expires.
* Both groups are transplant recipients, so the contrast is disease severity
  rather than disease against health, and the grades are unbalanced across
  patients. `inst/scripts/demo_data.R` states both, and the confounding
  diagnostic is the check to read before interpreting the contrast.

## Documentation

* The demonstration configuration now declares two `functional_blocks:` and one
  entry under `ratios:` in addition to its five populations, so a default run
  writes all 22 figures the package can produce from a cohort with no volumetric
  counting, rather than the 20 that the `populations:` block alone reaches.
  `absolute_counts.png` and `absolute_counts_qc.png` are the two it cannot, and
  the worked example says why and documents the measurement they need instead of
  filling the gap with invented counts.
* `functional_blocks:` and `ratios:` had no syntax reference. Both are now
  documented in the Gating article, including the requirement
  that decides whether a block is meaningful: a marker must not be read inside a
  gate its own threshold helped draw, because a percent positive pinned at 100 in
  every sample has zero variance and measures the definition rather than the
  biology.
* The `--absolute-counts` input format is documented in the Output article: the
  sheet layout, how the unit label is read, and the two-key sample matching with
  its ambiguity rule.
* The worked example carries every figure the run produces, each with what it
  measures and what this cohort shows, and each with alt text.
* New `options.Rmd`, a reference for all 83 command-line options with their
  defaults and consequences. An audit found 26 of them documented nowhere in the
  README or the articles. It also states the convention that decides
  which options are on by default: analyses that only add output are, and the
  five that change numbers a previous run reported are not.
* Maintainer working files moved to `dev/`, which is excluded from the build, the
  container context and version control. `dev/README.md` records which documents
  are authoritative where they disagree.

## Acquisition-time quality control

* Every number a run reports for a sample is derived from that sample's pooled
  events, which is correct only if the instrument was doing the same thing
  throughout the acquisition. The Time channel was read and then discarded, so
  nothing checked. A partial clog, a bubble or a drift in laser power makes a
  file two instruments over its run, and one threshold then suits neither half.
* New `acquisition_qc.csv`, `acquisition_qc_bins.csv` and `acquisition_qc.png`.
  The Time channel is binned into equal-width intervals and two quantities are
  tracked: the event rate, which a clog lowers and a bubble spikes, and each
  channel's median, which catches a shift that leaves the rate untouched. Both
  are judged by robust z against the file's own bins.
* Bins are equal in TIME rather than equal in count. A bin defined to hold a
  fixed number of events cannot show that the rate changed.
* Nothing is removed. `acquisition_qc_impact.csv` states how far each population
  would move if the flagged intervals were excluded, which is what turns a flag
  into a decision: a file with a visible clog that moves no population by more
  than its own gate uncertainty does not need re-acquiring.
  `--drop-unstable-events` performs the removal and is recorded in the manifest.
* The detector is written directly rather than wrapping PeacoQC, which would add
  a Bioconductor dependency for a binned robust location test. Emmaneel et al.
  2022, Cytometry A 101:325 is the reference for the approach.
* The figure is drawn at the end of the run rather than where it is computed.
  Drawing it early changed the rendering of nine existing figures; the data
  behind them was provably identical either way, but a new diagnostic that
  silently re-renders every published figure is not an addition.

## Fluorescence-minus-one controls

* Control handling was one unstained tube per panel, used as the reference for
  every marker. That is the right control for where autofluorescence ends and
  the wrong one for where a marker's background ends in a panel, because it
  cannot show spillover. An FMO is the same panel with one reagent left out, so
  its distribution in that channel is the negative population under the
  spreading the real samples experience.
* Two optional sample-map columns, `fmo_for` and `control_group`. The first
  names the markers a file controls for; the second confines a control to the
  batch it was acquired in, since a reagent lot changes between batches.
* New threshold source `fmo_q995`, taking the same place in the resolution chain
  as the unstained control and named apart from it because the two are different
  experiments supporting different claims.
* New `fmo_agreement.csv`, which is the reason to have the feature rather than
  just the control. It reports the distance between the derived cut and its
  FMO-anchored equivalent in units of that threshold's own uncertainty. Within
  about one they agree to the precision either can claim, and the derived cut is
  corroborated by an independent experiment. Beyond about three one of them is
  wrong: far above the FMO the cut is discarding signal, far below it is calling
  spillover positive.

## Per-sample threshold overrides

* `--config` could pin a threshold for the whole run, which corrects one tube by
  applying one number to every sample and so reintroduces the fixed-coordinate
  bias the package exists to remove. A `sample_overrides:` block now corrects one
  sample and one marker.
* New source `manual`, distinct from `config`: the first says a named person
  moved this one cut for a stated reason, the second says the assay declares this
  cut everywhere.
* `thresholds_used.csv` gains `override_reason` and `override_by`, and the run
  manifest lists every override. Both are absent on a run that declares none, so
  that run writes the table it always wrote.
* An override matching no sample or marker in the cohort is reported rather than
  ignored. Silence there means the analyst believes a cut was corrected, the run
  says nothing, and the uncorrected number is published.
* `specification_conformance.csv` reports a hand-set marker as `manually set`
  rather than as agreement. A marker made to match the baseline by hand did not
  conform.

## Spillover spreading

* New `spreading_pairs.csv` and `spreading_receivers.csv`. Spreading is the one
  optical effect that removes a density minimum without moving anything else, so
  it is the most common reason a marker that should resolve does not, and the run
  could previously only report `quantile_fallback` with no cause.
* For each ordered channel pair, the spread of the receiver's negative population
  is compared between cells negative and positive for the source. Restricting to
  the receiver's own negatives is what makes it spreading rather than biology:
  co-expression moves the positive cells, not the width of the negatives.
* The actionable join is to the fallback rate. A marker that both fails to
  resolve in most samples and receives substantial spreading is reported as a
  panel design problem, which no gating strategy fixes. On the demonstration
  cohort CD38 and CCR7 are both flagged that way.
* This is a ranking from the samples in hand, not a spillover spreading matrix:
  the published SSM is computed from single-stain controls, which this package is
  not given.

## Run report

* New `report.html`, written by default. A run writes several dozen files and the
  reading order is the product: each check can invalidate the ones after it, and
  a directory listing presents a failed staining QC and a headline p-value as
  equals. The report puts them in order, states what each section answers, and
  links every claim to the file it came from. A run that excluded samples says so
  above every result.
* Written as HTML directly rather than through rmarkdown, which would need
  pandoc: a report the documented execution path cannot produce would be worse
  than none. Figures are referenced rather than embedded, so the report is read
  in the results directory beside them.

## Opt-in changes to reported numbers

Both of these change existing numbers, so both default to the previous
behaviour and are recorded in the manifest.

* `--subsample rare` weights the embedding draw by inverse local density. A
  population at 0.3% contributes about 60 cells out of 20,000 under a uniform
  draw, which is enough to be a smudge and not enough to be a cluster, so the
  unsupervised cross-check cannot recover it. That makes the sampling the binding
  constraint on this package's own falsification claim for rare populations.
  `cells_umap.csv` gains `sampling_weight` so anything computed from the embedded
  cells can be weighted back to the true composition.
* `--calibration-beads` with `--calibration-values` converts channel units to
  MESF or ERF before any threshold is derived. Arbitrary units are comparable
  within an instrument and never between two, which is the ceiling on what
  `--baseline` can establish: it can say a cohort moved and not whether the assay
  or the cytometer did. A channel whose fit does not hold is left in instrument
  units and said to be, because a calibration nobody checked converts an honest
  arbitrary number into a dishonest absolute one.

# cyRAVEN 0.3.0

## Counting uncertainty and detection limits

* Every frequency now carries a second uncertainty beside the gate one: what it
  gets from the number of events behind it. The budget in 0.2.0 perturbed
  thresholds and nothing else, so a population of twelve events and one of twelve
  thousand, both sitting behind the same clean valley, were reported with the
  same uncertainty. Displacing a well-separated cut moves neither of them much.
  One of those numbers is worth acting on.
* New `counting_uncertainty()`. The interval is Wilson rather than the textbook
  `sqrt(p(1-p)/n)`, which goes to zero as p does and so claims perfect knowledge
  of a population nobody observed. The two agree to three figures once a
  population has a few hundred events, so nothing is given up in the common case
  to fix the boundary.
* `population_frequencies.csv` gains `n_parent_events`,
  `u_counting_pct_points`, `u_total_pct_points`, `pct_lo_total`,
  `pct_hi_total`, `lod_pct`, `loq_pct` and `detection`. `u_pct_points` still
  means gate placement alone and still holds the value it held before, and
  `pct_lo`/`pct_hi` are still built from it. Only the new columns are new.
* `group_comparison_stats.csv` gains `total_u_pct_points` and
  `difference_over_total_u`. `difference_over_gate_u` is untouched. The two
  separate for a rare population, where the cut can be well placed and the
  frequency still rest on too few events: the first ratio passes and the second
  does not.
* The limits follow the clinical event-count convention, `--lod-events` (20) and
  `--loq-events` (50), against the parent-gate events THIS run saw. That means
  `--max-events-per-file` raises every limit in proportion, which is the honest
  reading: a population under the limit of a subsample may be well resolved in
  the whole file, and the answer is to raise the cap rather than to believe the
  limit.
* New `detection_limits.png` counts, per population, how many samples clear each
  limit. A population mostly below the limit of quantification cannot be fixed by
  changing the gating, because the numerator is small for want of cells. One
  split across the limit is the dangerous case, since its group difference can be
  driven by which samples happened to clear it.
* Counting is deliberately absent from `uncertainty_budget.csv`, which answers
  which THRESHOLD a population's uncertainty comes from. Counting is not a
  threshold, and adding a term to that table would have changed a published
  figure to say something the file does not mean.
* The two components are not strictly independent, since displacing a cut also
  changes the count. Quadrature treats them as though they were, which is the
  same approximation the GUM makes for the marker terms; it is stated in the
  documentation rather than left to be discovered.

## MIFlowCyt report

* New `miflowcyt.md`, written by default beside the run manifest. MIFlowCyt is
  the ISAC reporting standard and is checked at submission by Cytometry A, Nature
  and PLOS. Its hardest section to write by hand is the one this package already
  knows in full -- the gating specification, the transform and its derived
  parameters, and how every threshold was obtained -- and its instrument section
  was sitting unused in memory, because `read_fcs_resolved()` keeps the whole
  keyword block and the pipeline read four keys out of it.
* Sections 3 and 4, instrument and data analysis, are completed from the keyword
  block and from the run: cytometer, serial, acquisition software, date, operator
  and event counts per file, then per panel a detector table carrying `$PnN`,
  `$PnS`, voltage, range and whether amplification was linear or logarithmic.
* Sections 1 and 2, experiment intent and specimen biology, are marked
  **TO BE COMPLETED** rather than omitted. An absent section reads as one that
  did not apply; a marked one reads as work outstanding, which is what it is. The
  same rule governs individual keywords: one the file does not carry is written
  as "not recorded in the FCS file", because its absence is a fact about the
  acquisition and is often the reason an analysis could not be done.
* Compensation is reported as applied, absent, or mixed. Mixed is a real and
  dangerous state -- some files carrying a `$SPILLOVER` matrix and others not --
  and both of the other two answers would be false for it.
* `--no-miflowcyt` skips it.

## Per-marker batch drift

* `--batch-column` now also writes `marker_batch_drift.csv` and
  `threshold_batch_drift.csv`. iLISI says whether the batches mix in the shared
  embedding, which is the right question and names nothing anyone can act on. A
  flagged marker names a reagent lot, a detector voltage, or a laser that was
  serviced between runs.
* `threshold_batch_drift.csv` cost nothing to add: `stats_threshold_drift()` was
  always generic in its grouping vector, and the pipeline had only ever handed it
  the study group. It is the same test, grouped by batch.
* `marker_batch_drift.csv` is the part that is new. A threshold is one number per
  sample, so the test above only sees drift that moves the CUT. A marker can
  change its spread, grow a tail, or lose the separation between its modes while
  the density minimum between them stays exactly where it was, and no threshold
  statistic can detect that. New `marker_batch_drift()` compares the
  distributions themselves.
* The statistic is the one-dimensional Earth Mover's distance, new `emd_1d()`:
  the L1 distance between two empirical quantile functions. No binning choice, no
  dependency, and it is in the units of the analysis scale, so it is reported as
  a distance rather than as a score. Since those units differ per marker it is
  also divided by the marker's own pooled MAD, which is what makes two markers
  comparable; `emd_over_mad` at or above 0.5 is flagged.
* Its subsampling borrows and returns the RNG stream, for the reason in 0.2.0.

## Fixes

* The RNG regression test was testing `withr`, not cyRAVEN. Its fixture used
  `withr::local_seed()`, and withr 3.0.2 restores the generator's position but
  not its state vector, so the fixture leaked a changed stream into a test whose
  entire purpose is to prove nothing leaks. The fixture now saves and restores by
  hand, the same way the package does. The package's own guard was correct
  throughout and is unchanged; verified directly by calling
  `threshold_uncertainty()` on a pre-computed vector and comparing
  `.Random.seed` and the next five draws either side.

# cyRAVEN 0.2.0

Three additions. All three are additive in the strict sense: every file the
previous version wrote is still written, with the same name, the same columns in
the same order, and the same values. Verified by running both versions on the
same cohort and comparing byte for byte, which is also how the RNG hazard below
was ruled out.

## Gate placement uncertainty

* Every reported frequency now carries a standard uncertainty saying how far it
  moves when the thresholds behind it move. Two components, combined in
  quadrature per the GUM convention: resampling the parent-gate events, and
  sweeping the settings `density_valley()` itself takes. The second is the
  honest form of the claim that automation removed analyst discretion. It did
  not, it fixed it, and this is how much was fixed.
* The parent gate is a term in every population's budget, because displacing the
  CD45 cut moves cells into and out of the denominator all of them are expressed
  against. On the development cohort it is the largest median contributor, which
  is what the operator-variability literature reports for manually gated data as
  well.
* `group_comparison_stats.csv` gains `difference_over_gate_u`. Below 1, the
  groups differ by less than the distance the cut itself moves. A p-value does
  not disclose that.
* New: `threshold_uncertainty.csv`, `uncertainty_budget.csv`,
  `frequency_uncertainty.png`, `uncertainty_budget.png`. On by default;
  `--no-uncertainty` restores the previous output exactly.
* The reported threshold is never touched. Perturbation runs on copies, so the
  numbers are identical with the analysis on or off.
* The RNG is borrowed and returned. `run_cyraven()` seeds once and STEP 6's UMAP
  cell selection draws from that one stream, so a new step consuming draws would
  have changed which cells are embedded and silently redrawn every UMAP in the
  run. Every entry point saves and restores `.Random.seed`; the embedding is
  bit-identical either way, and a test asserts it.
* `bootstrap_valley_rate` records how often a resample finds the cut at all. A
  threshold that comes and goes is not imprecise, it is unresolved, and it looks
  identical to a solid one in `thresholds_used.csv`.

## Conformance against a baseline

* New `--write-baseline` and `--baseline`. The existing peer check in
  `thresholds_used.csv` compares each sample against the others in its own run,
  which catches one bad tube. It cannot catch a cohort that moved as a whole,
  because the leave-one-out peer median moves with it. A baseline written from an
  accepted run is the fixed reference that can.
* `threshold_scale_qc.csv` keeps its within-run meaning. Repointing it at a
  baseline would have kept the filename and the column names while changing what
  the numbers mean, so the baseline comparison goes to
  `specification_conformance.csv` instead.
* A changed transform is reported once as "not comparable" rather than as every
  marker having drifted, and a redefined population is reported as a different
  measurement rather than a moving one.
* `--fail-on-drift` turns the verdict into an exit code for scheduled runs. It
  raises after the run is marked completed, because every output was still
  produced.

## Labels from another tool

* New `--external-labels`, which takes a CSV of cell labels this package did not
  produce -- a cyCONDOR clustering, for instance -- and learns a gating strategy
  for each one. `learn_convex_gate()` already accepted an arbitrary label; what
  was missing was a way to supply one, a way to find out whether the result
  transfers, and a file the instrument can read.
* The join is on sample and event index, never position. Tools subsample
  independently, so row *i* of one table is not row *i* of another and a
  positional join mislabels every cell without erroring.
* New `gate_transferability()` refits the whole strategy with one donor withheld
  and scores it on that donor, once per donor. The existing held-out metric
  reserves CELLS, which come from the same donors acquired in the same tubes, so
  it can look excellent on a gate that fails on the next patient. Report the
  minimum across donors, not the mean.
* New `--export-gates` writes ISAC Gating-ML 2.0 plus a plain table of vertices,
  both in the linear units the FCS file stores. A gate that stays in R cannot be
  sorted on.
* Polygon edges are subdivided before inversion. An edge that is straight on the
  analysis scale is a curve in linear units, so inverse-transforming only the
  corners would emit a different region from the one that was fitted and
  validated.
* No new dependencies. The XML is written directly rather than through a
  `GatingSet`, which keeps the export available in the container this package
  tests in.

# cyRAVEN 0.1.0

First packaged release. Previously a set of command-line R scripts; the analysis
is unchanged, the delivery is not.

## Standalone coverage

* New `--transform logicle` alongside the existing arcsinh path. Logicle is the
  flow-cytometry convention: linear near zero, so compensated negative values
  stay on scale rather than piling against an axis limit. Parameters are pooled
  per PANEL, not fitted per file, so every sample stays on one ruler and
  cross-sample medians remain comparable.
* The transform choice is not cosmetic. On a seven-colour T-cell panel the
  top-level populations agree to 0.1% between methods while the CCR7/CD45RA
  memory subsets move by tens of percent, because under arcsinh the CCR7
  threshold resolves to a density valley in some samples and a quantile fallback
  in others. Logicle finds a valley in every sample. `thresholds_used.csv`
  records which happened.
* New `--correct-batch`, which aligns each marker across batches by monotone
  quantile mapping. Being monotone means it cannot reorder cells within a batch,
  so it corrects location and spread without inventing structure.
* Batch correction REFUSES when Cramer's V between batch and group exceeds
  `--batch-max-cramers-v`. Where the two overlap that far, removing the batch
  and removing the finding are the same operation.
  `--force-batch-correction` overrides and is recorded in the run manifest.

## Learned gating strategies

* New: `--explain-clusters` derives a gating strategy for any cluster the
  population specification does not describe. `cluster_gate_agreement()` could
  already report that a cluster matched nothing; it could not say what the
  cluster *was*, which left the finding as a cluster number and a cell count --
  nothing anyone could act on at the instrument. `explain_cluster()` learns a
  short sequence of two-marker gates that selects those cells and reports how
  well each performs.
* Gates are convex polygons -- intersections of half-planes -- rather than the
  axis-aligned rectangles a conjunction of one-dimensional thresholds can
  express. Diagonal boundaries (CD4/CD8, CD14/CD16, FSC-A/FSC-H) cannot be
  captured by a rectangle without either admitting contaminants or rejecting
  real cells; `derive_singlet_band()` was already a hand-written special case of
  exactly this, and a polygon is its general form.
* No new dependencies. The objective's gradient is derived in closed form and
  the fit is 24 parameters, so `stats::optim`'s L-BFGS-B solves it directly with
  no automatic-differentiation package; `stats::prcomp` initialises and
  `grDevices::chull` tightens, both already imported.
* Every reported metric is computed on cells held out of the fit, with the
  in-sample value printed beside it. Eight free half-planes fitted to a few
  thousand cells can memorise them, so a resubstitution F1 is optimistic by
  construction and the size of that gap is information the reader needs.
* Strictly descriptive. A proposed gate says where cells sit in marker space,
  not that they are a real population; it carries no p-value, and the scored
  populations, frequencies and tested results are identical whether this runs or
  not.

## Packaging

* Reorganised into a standard R package: documented, namespaced, tested, and
  installable with `R CMD INSTALL`. The command-line entry point survives as
  `system.file("scripts", "cyraven.R", package = "cyRAVEN")` and calls the same
  `run_cyraven()` that is now exported.
* Mutable globals (`COLORS`, `REFERENCE_GROUP`) replaced by a private package
  environment with accessors: `fcs_colors()`/`set_fcs_colors()` and
  `reference_group()`/`set_reference_group()`. A namespace is locked after
  loading, so the previous pattern could not work in a package; assigning into
  the global environment instead is something a package must never do.
* All progress reporting moved from `cat()` to `message()`, so it can be
  suppressed, captured, and redirected. Verbosity is set once per session with
  `options(cyRAVEN.verbose = )` rather than threaded through every call.
* The figure raster ceiling is now `options(cyRAVEN.max_raster_px = )` instead of
  a hard-coded constant.

## Performance

All three changes below are exact: they compute the same numbers by a cheaper
route, and are covered by tests that assert bit-identity rather than closeness.

* **Cofactor derivation is roughly two orders of magnitude faster.** The
  bisection evaluated `asinh()` over the entire background vector on each of its
  40 iterations, around 264 million transcendental calls per sample at 300,000
  events. Because `asinh(./m)` is strictly increasing it maps order statistics to
  order statistics, and R's type-7 quantile interpolates between positions that
  depend only on `n` and `p`, never on `m`. The four order statistics the
  interquartile range needs are therefore selected once, and each iteration costs
  four scalar `asinh()` calls.
* **SOM node updates are O(n) per epoch instead of O(nodes x n).** The per-node
  `colSums(X[mapping == j, ])` loop is replaced by a single `rowsum()` pass,
  removing about 100 million redundant comparisons per `--cluster` run.
* **LISI neighbour selection uses a partial sort.** Only the identity of the k
  nearest neighbours affects the Simpson index, so the full `order()` of every
  distance row was unnecessary.

## Memory

* Each sample's raw expression matrix is released as soon as its transformed
  matrix exists, rather than being held for the whole run. Both were previously
  alive simultaneously during population scoring, which is exactly where an
  uncapped run was killed by the OOM reaper. Unstained controls are held back
  until every sample that could reference them has been scored, and
  `--keep-exprs` still retains everything.

## Fixes

* Long plot subtitles and captions are wrapped to the figure width. `ggplot2`
  does not wrap them, so a long one was drawn on a single line and silently
  clipped at the device edge, mid-sentence, with no warning.
* Heatmap tile labels choose black or white per tile by WCAG contrast ratio
  against the fill they sit on. A single fixed grey was unreadable on the dark
  end of a sequential palette, and which tiles were affected depended on the
  data.
* `--cofactor-from-first-sample` no longer collides with `--cofactor` through R's
  partial matching of `$` on lists. `optparse` omits `NULL`-default options from
  the list it returns, so `opt$cofactor` matched the longer name and returned
  `FALSE`, which was then used as a cofactor of zero: every marker became
  `asinh(x/0) = Inf` and every sample failed staining QC with a message that
  pointed nowhere near the cause.
