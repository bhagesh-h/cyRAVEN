build_option_list <- function() {
    list(
        optparse::make_option(
            "--files",
            type = "character",
            default = NULL,
            help = "FCS files: comma-separated paths or a glob in quotes"
        ),
        optparse::make_option(
            "--dir",
            type = "character",
            default = NULL,
            help = "directory to search for .fcs files (alternative to --files)"
        ),
        optparse::make_option(
            "--recursive",
            action = "store_true",
            default = FALSE,
            help = "search --dir recursively (cohorts in subdirectories)"
        ),
        optparse::make_option(
            "--pattern",
            type = "character",
            default = NULL,
            help = paste(
                "regex for filenames under --dir [default '[.]fcs$'].",
                "Use '[.]fcs( copy)?$' for duplicated archives"
            )
        ),
        optparse::make_option(
            "--exclude",
            type = "character",
            default = NULL,
            help = paste(
                "regex; matching paths are dropped after discovery.",
                "Default drops single-stain compensation controls,",
                "which are instrument setup files and not samples.",
                "Pass '' to keep everything"
            )
        ),
        optparse::make_option(
            "--max-events-per-file",
            type = "integer",
            default = 0L,
            dest = "max_events_per_file",
            help = paste(
                "read at most N events per file, sampled evenly through",
                "the acquisition (0 = all). Bounds peak memory on large",
                "cohorts; gate thresholds are derived from the subsample"
            )
        ),
        optparse::make_option(
            "--keep-margin-events",
            action = "store_true",
            default = FALSE,
            dest = "keep_margin_events",
            help = paste(
                "keep saturated events at the top of a marker or",
                "scatter channel's range, capping every value above",
                "the declared range at it, instead of removing them.",
                "By default saturated events (a pile of identical",
                "values at the top, any event at the top of an integer",
                "channel, or an isolated value far above the rest) are",
                "removed, as flowAI and PeacoQC do; values spreading",
                "on above a declared range that is too low are kept.",
                "Both are counted in margin_events.csv"
            )
        ),
        optparse::make_option(
            "--spillover",
            type = "character",
            default = NULL,
            dest = "spillover",
            help = paste(
                "CSV spillover matrix, one column per detector and ones on",
                "the diagonal, applied to every file in place of its own",
                "$SPILLOVER keyword. For conventional data acquired without",
                "one, or a matrix recomputed from single-stain controls. With",
                "--platform mass: a matrix measured on single-stained beads,",
                "applied by non-negative least squares"
            )
        ),
        optparse::make_option(
            "--compute-spillover",
            action = "store_true",
            default = FALSE,
            dest = "compute_spillover",
            help = paste(
                "compute the spillover matrix from the controls in",
                "--single-stains and use it for every file in place of",
                "its own $SPILLOVER. Conventional data only. Off by",
                "default. The run stops when a stained detector has no",
                "control whose estimates agree; spillover_controls.csv",
                "gives the reason for each"
            )
        ),
        optparse::make_option(
            "--platform",
            type = "character",
            default = "fluorescence",
            help = paste(
                "fluorescence (conventional and spectral), or mass for",
                "mass cytometry (CyTOF). Mass files must already be",
                "bead-normalised. Beads, debris and doublets are then",
                "removed by 140Ce, the DNA intercalator, event length",
                "and the Gaussian parameters instead of scatter, the",
                "arcsinh cofactor is 5, and metal spillover is",
                "screened instead of fluorescence spreading [%default]"
            )
        ),
        optparse::make_option(
            "--outdir",
            type = "character",
            default = "results",
            help = "output directory [%default]"
        ),
        optparse::make_option(
            "--samples",
            type = "character",
            default = NULL,
            dest = "samples",
            help = paste(
                "THE STANDARD INPUT: one CSV, one row per FCS file, carrying",
                "the file's identity, its subject's attributes, its study",
                "variables and any externally measured counts in",
                "'count.<population>' columns. Replaces --sample-map,",
                "--patient-table and --absolute-counts, which stay supported",
                "and cannot be combined with it. Write a template covering",
                "every input file with --write-samples, check it with",
                "--check. See \"Sample sheet\" in the Inputs and options",
                "article."
            )
        ),
        optparse::make_option(
            "--write-samples",
            type = "character",
            default = NULL,
            dest = "write_samples",
            help = "write a sample-sheet template covering every input file, and exit"
        ),
        optparse::make_option(
            "--demo",
            type = "character",
            default = NULL,
            dest = "demo",
            help = paste(
                "write the demonstration cohort (35 FCS files, a",
                "sample sheet and a config) into this directory, and",
                "exit. Needs no other input."
            )
        ),
        optparse::make_option(
            "--write-template",
            type = "character",
            default = NULL,
            dest = "write_template",
            help = paste(
                "write the annotated config template to this file,",
                "and exit. Needs no other input."
            )
        ),
        optparse::make_option(
            "--check",
            action = "store_true",
            default = FALSE,
            dest = "check_only",
            help = paste(
                "validate the inputs and exit without analysing:",
                "reads every FCS header, resolves the sheet against",
                "the files, checks the config parses and reports what",
                "the run would do. Seconds rather than the full run."
            )
        ),
        optparse::make_option(
            "--list-channels",
            action = "store_true",
            default = FALSE,
            dest = "list_channels",
            help = paste(
                "list every acquisition parameter and exit: index, detector",
                "name ($PnN), description ($PnS), and the symbol the run",
                "resolves it to, which is the name a population specification",
                "must use. Reads headers only, and reports whether every file",
                "carries the same panel. Needs no sheet and no config. With",
                "--ignore-channels and --panel-optional-markers it compares",
                "the files as the run will, beside the split without them."
            )
        ),
        optparse::make_option(
            "--sample-map",
            type = "character",
            default = NULL,
            dest = "sample_map",
            help = "CSV mapping file -> sample/patient (see README)"
        ),
        optparse::make_option(
            "--patient-table",
            type = "character",
            default = NULL,
            dest = "patient_table",
            help = "patient metadata CSV (German or English)"
        ),
        optparse::make_option(
            "--absolute-counts",
            type = "character",
            default = NULL,
            dest = "absolute_counts",
            help = paste(
                "externally measured absolute cell counts: .xlsx, .csv or",
                ".tsv, wide format (row 1 = population names, column 1 =",
                "sample id/filename, matched against --sample-map). Requires",
                "--sample-map. Produces absolute_counts_qc.png (inspect",
                "first), absolute_counts.png/.csv and, with --group-column,",
                "absolute_counts_stats.csv. See system.file(",
                "'examples', package = 'cyRAVEN')"
            )
        ),
        optparse::make_option(
            "--auto-fix-gates",
            action = "store_true",
            default = FALSE,
            dest = "auto_fix_gates",
            help = paste(
                "act on the observation that a hierarchy gate rests on a",
                "quantile fallback rather than a density minimum. A fallback",
                "fixes that gate's retention by construction -- exactly 90%",
                "for the live gate, 10% for CD45, 40% for scatter -- because",
                "the constant, not the data, decides it. Under this flag such",
                "a gate is SKIPPED and its parent carried through unchanged,",
                "on the grounds that no minimum means one population rather",
                "than two. Changes every count in an affected file, so it is",
                "opt-in. Writes gate_adjustments.csv naming every gate",
                "changed and why. Implies --peer-cuts for the population",
                "markers."
            )
        ),
        optparse::make_option(
            "--peer-cuts",
            action = "store_true",
            default = FALSE,
            dest = "peer_cuts",
            help = paste(
                "replace a population cut the sample's own density",
                "cannot support with what the other samples' cuts say.",
                "Where most samples of the panel found a density minimum",
                "for the marker, a sample without one (quantile fallback",
                "or tail rule) takes the median of those minima; otherwise",
                "a fallback, or a tail cut far from the others, takes the",
                "median of the other cuts. Source peer_median, the original",
                "kept in derived_threshold, one row per change in",
                "gate_adjustments.csv. Peers are the samples of the same",
                "tissue (--tissue-column), across groups and conditions,",
                "or the panel's samples where the tissue has too few.",
                "Changes counts, so it is opt-in"
            )
        ),
        optparse::make_option(
            "--tissue-column",
            type = "character",
            default = NULL,
            dest = "tissue_column",
            help = paste(
                "sample-sheet column naming the tissue or specimen type",
                "(blood, spleen, lung). --peer-cuts takes peers from the",
                "samples of the same tissue: autofluorescence and the",
                "negative populations differ between tissues. Where a tissue",
                "has too few samples to set the cut, the panel's samples are",
                "the peers, and the reason says so. The live-share check in",
                "staining_qc.csv compares samples of the same tissue too, as",
                "digests differ in viability. Default: a column named tissue,",
                "if there is one; without it, all samples are peers"
            )
        ),
        optparse::make_option(
            "--total-counts",
            type = "character",
            default = NULL,
            dest = "total_counts",
            help = paste(
                "externally measured TOTAL cell yield per acquisition: .xlsx,",
                ".csv or .tsv, wide format, optionally blocked by timepoint",
                "(block label row, then a 'Patient' header beside a count",
                "header such as 'PBMC count x 10^6'). Joined on patient_id",
                "AND timepoint, so a yield stays attached to one draw.",
                "Multiplies each population share to give cells_absolute,",
                "which unlike a frequency can show every population moving",
                "the same way. Reported in its own columns and its own test,",
                "never replacing the share. Requires a sample sheet."
            )
        ),
        optparse::make_option(
            "--reference-date",
            type = "character",
            default = NULL,
            dest = "reference_date",
            help = paste(
                "YYYY-MM-DD used to derive age from date of birth and",
                "to place 2-digit years [default: today]. Set this to a",
                "fixed study date to make ages reproducible across runs."
            )
        ),
        optparse::make_option(
            "--group-column",
            type = "character",
            default = NULL,
            dest = "group_column",
            help = paste(
                "patient-table column defining the comparison groups",
                "[default: the resolved 'cohort' column, if present].",
                "Enables the between-group abundance figure and tests."
            )
        ),
        optparse::make_option(
            "--reference-group",
            type = "character",
            default = NULL,
            dest = "reference_group",
            help = paste(
                "group every other group is tested against, e.g.",
                "'controls' [default: first alphabetically].",
                "Drawn unfilled and leftmost in each panel."
            )
        ),
        optparse::make_option(
            "--p-adjust-display",
            type = "character",
            default = "raw",
            dest = "p_adjust_display",
            help = paste(
                "which p-value the figure brackets show: 'raw' or 'BH'",
                "[default raw]. Both are always written to the CSV."
            )
        ),
        optparse::make_option(
            "--config",
            type = "character",
            default = NULL,
            help = "YAML config of threshold/population overrides"
        ),
        optparse::make_option(
            "--write-config",
            type = "character",
            default = NULL,
            dest = "write_config",
            help = "derive everything, write this YAML config, and exit"
        ),
        optparse::make_option(
            "--write-sample-map",
            type = "character",
            default = NULL,
            dest = "write_sample_map",
            help = "write a sample-map template and exit"
        ),
        optparse::make_option(
            "--cells-per-sample",
            type = "integer",
            default = 20000L,
            dest = "cells_per_sample",
            help = "cells drawn per sample [%default]"
        ),
        optparse::make_option(
            "--max-cells",
            type = "integer",
            default = 200000L,
            dest = "max_cells",
            help = "overall cell ceiling per embedding [%default]"
        ),
        optparse::make_option(
            "--no-equalise",
            action = "store_true",
            default = FALSE,
            dest = "no_equalise",
            help = paste(
                "embed every gated cell up to --cells-per-sample, instead of",
                "drawing about the same number from each sample. By default",
                "no sample contributes more than the lower quartile of the",
                "per-sample counts, so a sample with many cells cannot",
                "dominate the map; this turns that off, as cyCONDOR does"
            )
        ),
        optparse::make_option(
            "--cofactor",
            type = "double",
            default = NULL,
            help = "fixed asinh cofactor (default: derive per panel)"
        ),
        optparse::make_option(
            "--n-neighbors",
            type = "integer",
            default = 30L,
            dest = "n_neighbors",
            help = "UMAP n_neighbors [%default]"
        ),
        optparse::make_option(
            "--min-dist",
            type = "double",
            default = 0.3,
            dest = "min_dist",
            help = "UMAP min_dist [%default]"
        ),
        optparse::make_option(
            "--umap-scale",
            type = "character",
            default = "auto",
            dest = "umap_scale",
            help = paste(
                "how each marker is scaled before the UMAP and the clustering:",
                "'none', 'range' (0.5th-99.5th percentile range), 'robust'",
                "(median/MAD) or 'zscore'. 'auto' uses none under --transform",
                "logicle or --per-marker-cofactor, whose scale is already",
                "shared by every channel, and range otherwise",
                "[default %default]"
            )
        ),
        optparse::make_option(
            "--singlet-mad-k",
            type = "double",
            default = 3,
            dest = "singlet_mad_k",
            help = "singlet band width in MADs [%default]"
        ),
        optparse::make_option(
            "--min-cd45-pct",
            type = "double",
            default = 5,
            dest = "min_cd45_pct",
            help = "staining QC floor, %% CD45+ of live [%default]"
        ),
        optparse::make_option(
            "--min-live-pct",
            type = "double",
            default = NA,
            dest = "min_live_pct",
            help = paste(
                "the assay's minimum live share of single cells, %%; a sample",
                "below it fails staining QC. Unset, the share is reported in",
                "staining_qc.csv and not judged [unset]"
            )
        ),
        optparse::make_option(
            "--include-qc-failed",
            action = "store_true",
            default = FALSE,
            dest = "include_qc_failed",
            help = paste(
                "include declared samples (not controls) that fail staining",
                "QC (no separable CD45+ mode, or below --min-cd45-pct) instead",
                "of excluding them. Their pct_of_cd45_pos carries no real",
                "evidence, see staining_qc.csv's verdict for which samples",
                "were forced in, and treat their numbers with caution"
            )
        ),
        optparse::make_option(
            "--viability-marker",
            type = "character",
            default = NULL,
            dest = "viability_marker",
            help = "viability dye name (default: auto-detect)"
        ),
        optparse::make_option(
            "--viability-dead-side",
            type = "character",
            default = NULL,
            dest = "viability_dead_side",
            help = paste(
                "which side of the viability dye the dead cells are on:",
                "'upper' for amine-reactive and DNA dyes (Zombie,",
                "LIVE/DEAD, 7-AAD, DAPI, PI, SYTOX, DRAQ7), which stain",
                "dead cells brightly, or 'lower' for a live-cell dye",
                "(calcein-AM and the like) [default upper]"
            )
        ),
        optparse::make_option(
            "--umap-markers",
            type = "character",
            default = NULL,
            dest = "umap_markers",
            help = paste(
                "comma-separated lineage markers preferred as UMAP features",
                "(default: a built-in panel-agnostic lineage list; markers",
                "absent from a given panel are skipped). Override this for a",
                "panel where that default list has fewer than 2 matches",
                "instead of relying on the automatic all-eligible-markers",
                "fallback"
            )
        ),
        optparse::make_option(
            "--umap-markers-all",
            action = "store_true",
            default = FALSE,
            dest = "umap_markers_all",
            help = "use every eligible marker as a UMAP feature instead of preferring lineage markers"
        ),
        optparse::make_option(
            "--umap-fast",
            action = "store_true",
            default = FALSE,
            dest = "umap_fast",
            help = paste(
                "run the UMAP's optimisation on every thread (uwot",
                "batch = TRUE): about 2.5x faster and reproducible",
                "with a seed, but different coordinates from the",
                "default; gate-based numbers are unaffected"
            )
        ),
        optparse::make_option(
            "--threads",
            type = "integer",
            default = 0L,
            help = paste(
                "threads for the UMAP and for the gate-uncertainty",
                "bootstrap (one sample per worker; results do not",
                "depend on the number), 0 = all cores [%default]"
            )
        ),
        optparse::make_option(
            "--seed",
            type = "integer",
            default = 42L,
            help = "RNG seed [%default]"
        ),
        optparse::make_option(
            "--keep-exprs",
            action = "store_true",
            default = FALSE,
            dest = "keep_exprs",
            help = "include raw expression matrices in the saved session (large)"
        ),
        optparse::make_option(
            "--no-session",
            action = "store_true",
            default = FALSE,
            dest = "no_session",
            help = "skip writing session_state.RData"
        ),
        # Bead calibration. Optional, because it changes every reported
        # intensity; recorded in the manifest.
        optparse::make_option(
            "--calibration-beads",
            type = "character",
            default = NULL,
            dest = "calibration_beads",
            help = paste(
                "FCS file of calibration beads acquired on the same",
                "instrument and settings as the samples. Requires",
                "--calibration-values. Converts channel units to the",
                "assigned units (MESF or ERF) before any threshold is",
                "derived, so every intensity in the run changes"
            )
        ),
        optparse::make_option(
            "--calibration-values",
            type = "character",
            default = NULL,
            dest = "calibration_values",
            help = paste(
                "CSV of assigned bead values: a 'marker' column and",
                "one column per bead population, or long form with",
                "'marker', 'peak' and 'value'. Supplied by the bead",
                "manufacturer for that lot"
            )
        ),
        optparse::make_option(
            "--calibration-min-r2",
            type = "double",
            default = 0.98,
            dest = "calibration_min_r2",
            help = paste(
                "fit quality below which a channel is left in",
                "instrument units rather than converted on a fit that",
                "does not hold [default %default]"
            )
        ),

        # Which cells reach the embedding. Optional, because it changes the
        # figures. Frequencies, MFIs and tests are computed per sample from all
        # gated events and are not affected.
        optparse::make_option(
            "--subsample",
            type = "character",
            default = "uniform",
            dest = "subsample",
            help = paste(
                "how cells are drawn for the embedding: 'uniform'",
                "(default, reproduces the sample's composition) or",
                "'rare' (weights by inverse local density, so a",
                "population too small to form a cluster under a",
                "uniform draw can still be recovered by --cluster).",
                "'rare' changes which cells are embedded and",
                "therefore every UMAP figure, and adds a",
                "sampling_weight column to cells_umap.csv"
            )
        ),

        # ---- spillover spreading ---------------------------------------------
        optparse::make_option(
            "--single-stains",
            type = "character",
            default = NULL,
            dest = "single_stains",
            help = paste(
                "directory of single-stain compensation controls. The",
                "spillover spreading matrix (Nguyen et al. 2013) is",
                "computed from them and written to",
                "spillover_spreading_matrix.csv, and each control is",
                "checked (refused when saturated or without signal) in",
                "single_stain_controls.csv. A file named unstain* or",
                "autofluor* is the unstained reference. They are read only",
                "for this and are never analysed as samples"
            )
        ),
        optparse::make_option(
            "--reference-spectra",
            type = "character",
            default = NULL,
            dest = "reference_spectra",
            help = paste(
                "directory holding AutoSpectral's fluorophore_database.csv",
                "and <instrument>_spectral_reference_library.csv (for example",
                "a checkout's inst/extdata). The container images hold them",
                "and use them without this option. The panel's expected",
                "spreading (cosine similarity, hotspot, complexity index) is",
                "written to panel_spectral_complexity.csv. Without it, an",
                "installed AutoSpectral is used; with neither, skipped"
            )
        ),
        optparse::make_option(
            "--raw-files",
            type = "character",
            default = NULL,
            dest = "raw_files",
            help = paste(
                "directory of the RAW detector files of spectral samples",
                "given unmixed. Each is paired with its sample by its",
                "events, the matrix used is recovered, and what the",
                "unmixing left unexplained is written to",
                "unmixing_residual.csv and unmixing_residual_dyes.csv.",
                "Unmixing that was weighted or chose autofluorescence",
                "per cell is named and not judged"
            )
        ),
        optparse::make_option(
            "--no-spreading",
            action = "store_true",
            default = FALSE,
            dest = "no_spreading",
            help = paste(
                "skip the spillover spreading report. It measures, per",
                "channel pair, how much wider a marker's negative population",
                "becomes when another channel is bright, which is the usual",
                "reason a marker resolves no density minimum"
            )
        ),
        optparse::make_option(
            "--spreading-max-samples",
            type = "integer",
            default = 8L,
            dest = "spreading_max_samples",
            help = paste(
                "samples contributing to the spreading report. The",
                "ranking stabilises well before a whole cohort is",
                "used [default %default]"
            )
        ),

        # ---- acquisition-time quality control --------------------------------
        # On by default and report-only: it writes new files and changes nothing
        # that existed. Removal of the flagged events is a separate, opt-in
        # decision, because removing events changes every count in the file.
        optparse::make_option(
            "--no-acquisition-qc",
            action = "store_true",
            default = FALSE,
            dest = "no_acquisition_qc",
            help = paste(
                "skip the acquisition-time stability check. It bins the Time",
                "channel and reports intervals whose event rate or channel",
                "medians depart from the rest of the file, which is what a",
                "clog, a bubble or a settings change looks like"
            )
        ),
        optparse::make_option(
            "--acquisition-bins",
            type = "integer",
            default = 40L,
            dest = "acquisition_bins",
            help = paste(
                "equal-width Time intervals per file. More bins",
                "resolve a shorter disturbance and make each bin's",
                "mean noisier [default %default]"
            )
        ),
        optparse::make_option(
            "--acquisition-mad-k",
            type = "double",
            default = 5,
            dest = "acquisition_mad_k",
            help = paste(
                "robust z above which an interval is flagged",
                "[default %default]"
            )
        ),
        optparse::make_option(
            "--drop-unstable-events",
            action = "store_true",
            default = FALSE,
            dest = "drop_unstable_events",
            help = paste(
                "EXCLUDE the flagged intervals from the analysis.",
                "Off by default: this changes every count, every",
                "threshold and every frequency in the affected files.",
                "Read acquisition_qc_impact.csv first, which states",
                "what each population would move by, and compare it",
                "against that population's gate uncertainty"
            )
        ),
        optparse::make_option(
            "--peacoqc",
            action = "store_true",
            default = FALSE,
            dest = "peacoqc",
            help = paste(
                "remove the events PeacoQC flags (Emmaneel et al. 2022)",
                "before any gate is derived, its input prepared as its",
                "vignette prescribes. Needs a Time channel and the",
                "PeacoQC package. Off by default: it changes every",
                "count. Writes peacoqc_summary.csv; replaces",
                "--drop-unstable-events when both are given"
            )
        ),

        optparse::make_option(
            "--no-report",
            action = "store_true",
            default = FALSE,
            dest = "no_report",
            help = paste(
                "skip report.html, which indexes every output in the",
                "order the documentation says they must be read.",
                "Written by default, with every figure and table",
                "embedded so the file can be moved on its own"
            )
        ),
        # Embedding the figures is the default, because the report can then be
        # moved. A cohort with 160 figures gives a report of about 110 MB. With
        # links the report is a few megabytes and needs the output folder.
        optparse::make_option(
            "--report-images",
            type = "character",
            default = "embed",
            dest = "report_images",
            metavar = "embed|link",
            help = paste(
                "how report.html and explore_report.html carry their",
                "figures. 'embed' [default] puts every figure inside",
                "the file, so it can be emailed or archived on its",
                "own. 'link' references the PNGs beside it instead:",
                "a report of a few MB that opens at once, but shows",
                "its figures only while it stays in the results",
                "directory. Tables are embedded either way"
            )
        ),
        optparse::make_option(
            "--no-miflowcyt",
            action = "store_true",
            default = FALSE,
            dest = "no_miflowcyt",
            help = paste(
                "skip miflowcyt.md, the ISAC-structured report of",
                "the instrument configuration and the analysis.",
                "Written by default; the sections needing a human",
                "are marked outstanding rather than left out"
            )
        ),

        # FlowJo export. Optional, because it writes one FCS file per sample and
        # a concatenated file of all cells, which about doubles the size of the
        # output.
        optparse::make_option(
            "--flowjo-export",
            action = "store_true",
            default = FALSE,
            dest = "flowjo_export",
            help = paste(
                "ALSO write UMAP-annotated FCS files for interactive",
                "inspection in the FlowJo GUI. Every default output is still",
                "produced; this adds to them. FlowJo's command line cannot",
                "compute a UMAP (it is a plugin), so the embedding is carried",
                "in as extra FCS parameters. See \"Gates are needed on the",
                "instrument or in FlowJo\" in the Get started article"
            )
        ),
        optparse::make_option(
            "--flowjo-outdir",
            type = "character",
            default = NULL,
            dest = "flowjo_outdir",
            help = "directory for --flowjo-export output [default <outdir>/flowjo]"
        ),
        optparse::make_option(
            "--flowjo-no-concat",
            action = "store_true",
            default = FALSE,
            dest = "flowjo_no_concat",
            help = paste(
                "with --flowjo-export, skip the concatenated",
                "_ALL_SAMPLES.fcs and write per-sample files only"
            )
        ),
        optparse::make_option(
            "--flowjo-no-groups",
            action = "store_true",
            default = FALSE,
            dest = "flowjo_no_groups",
            help = paste(
                "with --flowjo-export, skip the per-group",
                "_GROUP_<cohort>.fcs files"
            )
        ),
        # There is no --add-subsets option. The subset layer only annotates
        # explore clusters and is applied whenever explore runs. It must not add
        # populations to the specification; see R/subsets.R.
        #
        # The figures per timepoint are optional, because they multiply the
        # number of figures by the number of visits. The pooled figures are
        # always written.
        #
        # Adaptive thresholds are optional, because a different cut changes
        # every frequency below it.
        #
        # An optional marker is kept for scoring and only left out of the panel
        # fingerprint, so a reagent added during a cohort does not divide the
        # run into two embeddings. --ignore-channels removes the channel
        # entirely.
        optparse::make_option(
            "--panel-optional-markers",
            type = "character",
            default = NULL,
            dest = "panel_optional_markers",
            help = paste(
                "comma-separated markers that do NOT define the",
                "panel. A marker stained in only some files normally",
                "splits the cohort into separate panels, each with",
                "its own embedding and figure set. Named here, the",
                "files stay one panel and one embedding, and a",
                "population needing the marker scores where it",
                "exists and is UNAVAILABLE where it does not."
            )
        ),
        optparse::make_option(
            "--fmo-sets-cut",
            action = "store_true",
            default = FALSE,
            dest = "fmo_sets_cut",
            help = paste(
                "let a true fluorescence-minus-one control set the cut even",
                "where the sample's own density valley sits higher, so",
                "dim-positive events between the FMO's edge and the valley",
                "count as positive. The valley stays in derived_threshold.",
                "Minus-multiple and unstained tubes are never used this way"
            )
        ),
        optparse::make_option(
            "--adaptive-gates",
            action = "store_true",
            default = FALSE,
            dest = "adaptive_gates",
            help = paste(
                "choose each threshold by sweeping the kernel bandwidth and",
                "trying the tail and Otsu rules, scoring every candidate by",
                "how deep a density gap it sits in, instead of one fixed",
                "smoothing with a quantile fallback. Cuts are reported under",
                "the method that won, so thresholds_used.csv says how each",
                "one was placed."
            )
        ),
        optparse::make_option(
            "--split-by-timepoint",
            action = "store_true",
            default = FALSE,
            dest = "split_by_timepoint",
            help = paste(
                "also write the whole figure set once per timepoint",
                "into by_timepoint/<level>/, using the sample sheet's",
                "timepoint column. The embedding, the thresholds and",
                "the statistics are NOT recomputed per visit -- only",
                "the rows drawn are restricted -- so positions and",
                "cuts stay comparable between visits. The pooled",
                "figures are still written. Ignored when the sheet",
                "has no timepoint with two or more levels."
            )
        ),
        # "Other CD45+" holds the cells that match no definition. It is often
        # the largest label and would cover the populations on a UMAP, so it is
        # hidden in the figures. The cells are still gated, counted and written
        # to every table. --other shows them.
        optparse::make_option(
            "--other",
            action = "store_true",
            default = FALSE,
            dest = "include_other",
            help = paste(
                "draw the 'Other CD45+' catch-all on the UMAP figures",
                "AND carry it as a row in population_frequencies.csv,",
                "so it reaches population_marker_heatmap.png and",
                "cohort_composition_heatmap.png. It is the CD45+ cells",
                "no definition matched, and therefore the direct",
                "measure of how much of the data the specification",
                "does not describe: without it a spec covering a fifth",
                "of the parent looks like one covering all of it.",
                "[off by default; adds a row, changes no existing one]"
            )
        ),
        # marker_umaps_by_group/ holds one PNG per marker, 40 files for a panel
        # of 40 markers. Turning it off changes no table.
        optparse::make_option(
            "--no-marker-group-umaps",
            action = "store_true",
            default = FALSE,
            dest = "no_marker_group_umaps",
            help = paste(
                "skip marker_umaps_by_group/, one full-size UMAP per",
                "marker [written by every run; split by group where a",
                "group column resolves to 2+ groups, one panel per",
                "marker where it does not]"
            )
        ),

        # Extended analyses. A flag that only adds an output is on by default. A
        # flag that changes an existing number is off by default or can be
        # turned off.

        optparse::make_option(
            "--no-differential-state",
            action = "store_true",
            default = FALSE,
            dest = "no_differential_state",
            help = paste(
                "skip the sample-level differential-state tests",
                "(marker_state_stats.csv + marker_state.png)"
            )
        ),
        optparse::make_option(
            "--no-heatmaps",
            action = "store_true",
            default = FALSE,
            dest = "no_heatmaps",
            help = paste(
                "skip the population phenotype heatmap and the cohort",
                "composition heatmap"
            )
        ),
        optparse::make_option(
            "--export-cell-labels",
            action = "store_true",
            default = FALSE,
            dest = "export_cell_labels",
            help = paste(
                "write cell_labels.csv.gz: every CD45+ event with its",
                "number in the FCS file, its exclusive label and a 0/1",
                "column per population, without embedding it"
            )
        ),
        optparse::make_option(
            "--export-filtered-fcs",
            type = "character",
            default = "cd45",
            dest = "export_filtered_fcs",
            help = paste(
                "write the events left after each step as FCS files",
                "under filtered_fcs/, one folder per step and one file",
                "per sample, with a table of the step that removed each",
                "event. Comma-separated: margins, acquisition,",
                "leukocytes, singlets, live, cd45, populations, or all;",
                "none writes no files [%default]"
            )
        ),
        optparse::make_option(
            "--filtered-values",
            type = "character",
            default = "stored",
            dest = "filtered_values",
            help = paste(
                "values in those files: 'stored', as the original holds",
                "them with its spillover matrix, or 'compensated',",
                "linear values with the matrix removed, for programs",
                "that do not compensate on import [%default]"
            )
        ),
        optparse::make_option(
            "--export-catalyst",
            action = "store_true",
            default = FALSE,
            dest = "export_catalyst",
            help = paste(
                "write the CD45+ cells for CATALYST under catalyst/:",
                "compensated FCS files, panel.csv and md.csv for",
                "prepData(), and a SingleCellExperiment with labels and",
                "UMAP when that package is installed"
            )
        ),
        optparse::make_option(
            "--export-spectre",
            action = "store_true",
            default = FALSE,
            dest = "export_spectre",
            help = paste(
                "write the CD45+ cells for Spectre under spectre/: one CSV",
                "per sample with linear and transformed values, label and",
                "UMAP, and sample_table.csv"
            )
        ),
        optparse::make_option(
            "--export-cycondor",
            action = "store_true",
            default = FALSE,
            dest = "export_cycondor",
            help = paste(
                "write the CD45+ cells as the object cyCONDOR works on",
                "(cycondor/<panel>/cyraven_fcd.rds), with transformed",
                "values, sample variables and the gated labels"
            )
        ),
        optparse::make_option(
            "--overlap-label",
            type = "character",
            default = "ambiguous",
            dest = "overlap_label",
            help = paste(
                "label of a cell matched by two COMPETING definitions",
                "(not nested, no declared population contained in both,",
                "e.g. NK cells and non-classical monocytes): 'ambiguous'",
                "(default) labels it 'Several definitions'; 'conditions'",
                "gives it the definition with more conditions, as before",
                "this option existed. Subsets of one lineage that cut",
                "across each other keep the label with more conditions",
                "(definition_overlaps.csv, column kind)"
            )
        ),
        optparse::make_option(
            "--ambiguous-label",
            action = "store_true",
            default = FALSE,
            dest = "ambiguous_label",
            help = paste(
                "give EVERY cell that matches two definitions, neither",
                "nested in the other, the label 'Several definitions',",
                "cross-cutting subsets of one lineage included",
                "(definition_overlaps.csv lists such pairs either way)"
            )
        ),
        optparse::make_option(
            "--allow-bead-controls",
            action = "store_true",
            default = FALSE,
            dest = "allow_bead_controls",
            help = paste(
                "use a declared control as a cut reference even when its",
                "scatter core is as tight as beads (scatter_core.csv);",
                "by default such a control is refused"
            )
        ),
        optparse::make_option(
            "--manual-frequencies",
            type = "character",
            default = NULL,
            dest = "manual_frequencies",
            help = paste(
                "CSV of manual-gating percentages (sample_id, population,",
                "percent, parent) to compare with; writes",
                "manual_agreement.csv (per population: bias, median",
                "absolute error, Bland-Altman limits, Lin's CCC) and",
                "manual_agreement_samples.csv. Only rows whose parent is",
                "CD45+ are compared"
            )
        ),
        optparse::make_option(
            "--manual-map",
            type = "character",
            default = NULL,
            dest = "manual_map",
            help = paste(
                "with --manual-frequencies or --manual-membership: CSV",
                "mapping manual_population to cyraven_population; names",
                "are never matched by similarity"
            )
        ),
        optparse::make_option(
            "--manual-membership",
            type = "character",
            default = NULL,
            dest = "manual_membership",
            help = paste(
                "folder with one CSV per FCS file: a column 'event' (from",
                "1) and a 0/1 column per manual population, as",
                "inst/scripts/manual_from_flowjo.sh makes them from a",
                "FlowJo workspace. Writes manual_agreement_events.csv:",
                "precision, recall and F1 per sample and population, and",
                "the first gate at which the two gatings part. The map may",
                "also name leukocytes, singlets, live and CD45+"
            )
        ),
        optparse::make_option(
            "--state-test",
            type = "character",
            default = "rank",
            dest = "state_test",
            help = paste(
                "marker-state tests: 'rank' (exact rank-sum, the",
                "primary result) or 'limma', which adds",
                "marker_state_stats_limma.csv: a moderated linear model",
                "(diffcyt-DS-limma), donor-blocked under",
                "--paired-column, with BH and two-stage",
                "Benjamini-Bogomolov adjustment [default %default]"
            )
        ),
        optparse::make_option(
            "--edger-test",
            type = "character",
            default = "lrt",
            dest = "edger_test",
            help = paste(
                "with --edger: 'lrt' (likelihood ratio, as",
                "diffcyt-DA-edgeR) or 'ql' (quasi-likelihood F test,",
                "which carries the dispersion's uncertainty)",
                "[default %default]. With --paired-column the design",
                "is blocked by donor either way"
            )
        ),
        optparse::make_option(
            "--edger-norm",
            type = "character",
            default = "none",
            dest = "edger_norm",
            help = paste(
                "with --edger: 'none' (library size = total count, the",
                "diffcyt default) or 'TMM' [default %default]"
            )
        ),
        optparse::make_option(
            "--edger-nested",
            action = "store_true",
            default = FALSE,
            dest = "edger_nested",
            help = paste(
                "with --edger: also test every declared population,",
                "nested ones included, as a share of its parent (its",
                "declared parent:, else CD45+) with a parent-count",
                "offset; writes edger_nested_stats.csv"
            )
        ),
        optparse::make_option(
            "--edger",
            action = "store_true",
            default = FALSE,
            dest = "edger",
            help = paste(
                "add a count-model abundance test: edgeR's negative",
                "binomial GLM on each sample's exclusive-label cell",
                "counts, as diffcyt-DA-edgeR runs it (populations with",
                "3+ cells in half the samples; tagwise dispersion, no",
                "trend; likelihood-ratio test per group against the",
                "reference; BH). Written to edger_abundance_stats.csv",
                "beside the rank tests, which stay primary. Needs edgeR"
            )
        ),
        optparse::make_option(
            "--no-compositional",
            action = "store_true",
            default = FALSE,
            dest = "no_compositional",
            help = paste(
                "skip the CLR (compositional) re-test of population",
                "frequencies and its concordance table"
            )
        ),
        optparse::make_option(
            "--no-confounding",
            action = "store_true",
            default = FALSE,
            dest = "no_confounding",
            help = paste("skip the age/sex confounding diagnostic")
        ),
        optparse::make_option(
            "--discover-controls",
            action = "store_true",
            default = FALSE,
            dest = "discover_controls",
            help = paste(
                "let a sample that fails staining QC become the unstained",
                "reference for its panel even though the sheet declares no",
                "control. Off by default: every threshold in that panel would",
                "then be the 99.5th percentile of that one sample, and if it",
                "is really a stained sample every population collapses to a",
                "fraction of a percent with no error raised. Declare the tube",
                "with is_control=TRUE instead wherever you can"
            )
        ),
        optparse::make_option(
            "--no-parametric",
            action = "store_true",
            default = FALSE,
            dest = "no_parametric",
            help = paste(
                "skip parametric_tests.csv and posthoc_tests.csv. Those hold",
                "the t-test, Welch's t-test, one-way and Welch's ANOVA, Tukey",
                "HSD, Games-Howell and Dunn, computed on logit-transformed",
                "percentages (log concentrations for cells/uL) with the",
                "normality and equal-variance checks recorded on every row.",
                "They are written beside the rank tests, never instead of",
                "them, and no existing table changes"
            )
        ),
        # Not called --threads: that name is used for the UMAP threads above,
        # and optparse stops on a duplicate name.
        optparse::make_option(
            "--read-threads",
            type = "integer",
            default = 1L,
            dest = "read_threads",
            help = paste(
                "read this many FCS files at once [default 1]. Distinct from",
                "--threads, which sets UMAP threads. Reading is the slowest",
                "stage on a large cohort and each file is independent, so",
                "this is close to linear up to the number of cores. MEMORY",
                "MULTIPLIES with it: each worker holds one full expression",
                "matrix, so 4 threads on 900 MB files needs roughly 4 times",
                "the peak RAM of 1. Everything after reading stays",
                "single-threaded, and results are identical whatever this is",
                "set to"
            )
        ),
        optparse::make_option(
            "--ignore-channels",
            type = "character",
            default = NULL,
            dest = "ignore_channels",
            help = paste(
                "comma-separated marker names to drop before anything else,",
                "including before the panel fingerprint. A channel present in",
                "some files and absent in others splits one cohort into",
                "several panels, each with its own cofactor, embedding and",
                "thresholds. Names are matched whole and case-insensitively,",
                "and a name containing '*' is a glob, so 'Dump*' catches",
                "every one that starts so while 'CD16' matches CD16 and not",
                "CD161. Use --list-channels to see the names.",
                "Autofluorescence channels from spectral unmixing are set",
                "aside without this"
            )
        ),
        optparse::make_option(
            "--no-group-tests",
            action = "store_true",
            default = FALSE,
            dest = "no_group_tests",
            help = paste(
                "keep the grouping but run no between-group test. Figures are",
                "still split and coloured by --group-column and every",
                "per-sample quantity is still reported; what is skipped is",
                "the abundance (with its parametric, --edger and",
                "--rank-ancova forms), functional-marker, ratio,",
                "absolute-count, marker-state and compositional comparisons.",
                "For a cohort that is worth describing but too small, or too",
                "confounded, to test. Diagnostics are NOT affected: batch",
                "mixing, confounding and threshold drift keep their own flags"
            )
        ),
        optparse::make_option(
            "--min-group-n",
            type = "integer",
            default = 3L,
            dest = "min_group_n",
            help = paste(
                "minimum samples in a group before it is tested",
                "[default 3]. Groups below it are reported in",
                "design_feasibility.csv rather than tested. Lowering",
                "this does not create power, it only permits a test",
                "whose smallest attainable p-value may exceed 0.05"
            )
        ),
        optparse::make_option(
            "--covariates",
            type = "character",
            default = "age,sex",
            dest = "covariates",
            help = paste(
                "comma-separated patient-table columns to screen as",
                "confounders [default %default]"
            )
        ),
        # A confounder is screened to judge a group difference, while a clinical
        # variable is itself the question, so it has its own flag
        # beside --covariates. A severity score, for example, cannot group
        # samples and is tested for association here.
        optparse::make_option(
            "--clinical-columns",
            type = "character",
            default = NULL,
            dest = "clinical_columns",
            help = paste(
                "comma-separated sheet columns to associate with every",
                "population and marker: a severity score, a lab value, an",
                "outcome flag. Numeric columns get Spearman, two-level",
                "columns Wilcoxon with Cliff's delta, more levels",
                "Kruskal-Wallis; BH-adjusted within each variable. Writes",
                "clinical_association* and its figures"
            )
        ),
        optparse::make_option(
            "--rank-ancova",
            action = "store_true",
            default = FALSE,
            dest = "rank_ancova",
            help = paste(
                "additionally fit an EXPLORATORY covariate-adjusted",
                "rank ANCOVA. Off by default: at single-digit n per",
                "cohort the adjustment is usually extrapolation,",
                "read confounding_diagnostics.csv first"
            )
        ),
        optparse::make_option(
            "--mixed-model",
            action = "store_true",
            default = FALSE,
            dest = "mixed_model",
            help = paste(
                "add a mixed-effects abundance model for repeated",
                "measures: a binomial GLMM of each population's",
                "exclusive-label count out of CD45+ with a random",
                "intercept per donor and per sample, testing the visit",
                "(and a between-donor --group-column, with its",
                "interaction) by likelihood ratio, BH per term. Uses",
                "every sample, incomplete donors included. Needs",
                "--paired-column, --condition-column and lme4. Written",
                "to mixed_abundance_stats.csv beside the paired tests"
            )
        ),
        optparse::make_option(
            "--mixed-random",
            type = "character",
            default = NULL,
            dest = "mixed_random",
            help = paste(
                "a second, crossed random intercept for --mixed-model:",
                "'acquisition_date' (from $DATE) or a sample-map or",
                "patient-table column"
            )
        ),
        optparse::make_option(
            "--mixed-bootstrap",
            type = "integer",
            default = 199L,
            dest = "mixed_bootstrap",
            help = paste(
                "parametric-bootstrap replicates per tested term for",
                "--mixed-model, whose p the BH adjustment uses",
                "[default %default; smallest p 1/(n+1)]. 0 keeps the",
                "chi-squared p, which rejected 7-18% of null data",
                "sets at 0.05 on a 13-donor design"
            )
        ),
        optparse::make_option(
            "--paired-column",
            type = "character",
            default = NULL,
            dest = "paired_column",
            help = paste(
                "patient-table or sample-map column identifying the",
                "PAIRING UNIT (e.g. donor) for a paired design.",
                "Requires --condition-column. Pairing cannot be",
                "inferred, so nothing paired runs without this"
            )
        ),
        optparse::make_option(
            "--condition-column",
            type = "character",
            default = NULL,
            dest = "condition_column",
            help = paste(
                "column naming the condition within a pair",
                "(e.g. timepoint), used with --paired-column"
            )
        ),
        optparse::make_option(
            "--batch-column",
            type = "character",
            default = NULL,
            dest = "batch_column",
            help = paste(
                "column identifying the acquisition batch (run date,",
                "operator, instrument). Enables the batch-mixing",
                "diagnostic. Measuring the effect is separate from",
                "removing it: add --correct-batch to correct, which",
                "is refused when batch and group overlap too far"
            )
        ),
        optparse::make_option(
            "--no-threshold-drift",
            action = "store_true",
            default = FALSE,
            dest = "no_threshold_drift",
            help = paste(
                "skip the check for gating thresholds that differ",
                "systematically between cohorts"
            )
        ),
        optparse::make_option(
            "--cluster",
            action = "store_true",
            default = FALSE,
            dest = "unsupervised",
            help = paste(
                "also run unsupervised clustering (SOM + consensus",
                "metaclustering) and cross-check it against the gate",
                "spec. Off by default because it adds runtime; it is",
                "the only output that can find a population the",
                "config does not describe"
            )
        ),
        optparse::make_option(
            "--cluster-k",
            type = "integer",
            default = 12L,
            dest = "cluster_k",
            help = "metaclusters for --cluster [default %default]"
        ),
        optparse::make_option(
            "--cluster-grid",
            type = "integer",
            default = 10L,
            dest = "cluster_grid",
            help = "SOM grid side for --cluster; grid^2 nodes [default %default]"
        ),
        optparse::make_option(
            "--transform",
            type = "character",
            default = "arcsinh",
            help = paste(
                "intensity transform: 'arcsinh' (default, cofactor",
                "derived from the data), 'logicle' (the flow",
                "cytometry convention -- linear near zero so",
                "compensated negatives stay on scale, parameters",
                "pooled per panel), or 'none' [default %default]"
            )
        ),
        optparse::make_option(
            "--logicle-m",
            type = "double",
            default = 4.5,
            dest = "logicle_m",
            help = "decades on the logicle display scale [default %default]"
        ),
        optparse::make_option(
            "--correct-batch",
            action = "store_true",
            default = FALSE,
            dest = "correct_batch",
            help = paste(
                "align each marker's distribution across batches",
                "before embedding. Requires --batch-column. REFUSES",
                "when batch is confounded with the study group,",
                "because there removing the batch and removing the",
                "finding are the same operation"
            )
        ),
        optparse::make_option(
            "--force-batch-correction",
            action = "store_true",
            default = FALSE,
            dest = "force_batch_correction",
            help = paste(
                "correct even when batch and group are confounded.",
                "The decision is recorded in the run manifest"
            )
        ),
        optparse::make_option(
            "--batch-max-cramers-v",
            type = "double",
            default = NULL,
            dest = "batch_max_cramers_v",
            help = paste(
                "refuse batch correction above this Cramer's V",
                "between batch and group. Default: Cohen's large",
                "association, w = 0.5, which is V = 0.5 for a",
                "two-level table and smaller for larger ones"
            )
        ),
        optparse::make_option(
            "--batch-pooled-goal",
            action = "store_true",
            default = FALSE,
            dest = "batch_pooled_goal",
            help = paste(
                "align every batch towards the pooled distribution of all",
                "samples, as before. By default each study group is aligned",
                "towards the mean of its quantiles over the batches every",
                "group was measured in, so a batch holding mostly one group",
                "does not pull that group towards the other, and groups",
                "measured in different batches stay on one scale"
            )
        ),
        # Selects how a correction is fitted. The check with Cramer's V comes
        # first and applies to every method; --force-batch-correction overrides
        # it.
        optparse::make_option(
            "--batch-method",
            type = "character",
            default = "quantile",
            dest = "batch_method",
            help = paste(
                "'quantile' fits one map per marker over the whole",
                "file; 'cluster' fits one per marker PER CELL TYPE,",
                "which is what a whole-file map cannot do when a",
                "detector shift moves bright and dim populations by",
                "different amounts. 'anchor' learns the maps from the",
                "samples marked anchor = TRUE in the sheet, one donor",
                "measured in every batch, and is not refused when batch",
                "and group coincide. 'cytonorm' is accepted for",
                "'cluster' but is not the CytoNorm package: no",
                "anchor samples are used [default %default]"
            )
        ),
        optparse::make_option(
            "--batch-cluster-k",
            type = "integer",
            default = 10L,
            dest = "batch_cluster_k",
            help = paste(
                "cell-type clusters to fit for --batch-method",
                "cluster [default %default]"
            )
        ),
        # ---- explore mode ----------------------------------------------------
        # Unsupervised discovery ALONGSIDE the declared analysis. Everything it
        # writes goes to <outdir>/explore/, so nothing here can alter an
        # existing output. Works with a specification (better: clusters get
        # named from per-sample thresholds) and without one (standalone,
        # no --config needed).
        optparse::make_option(
            "--explore",
            action = "store_true",
            default = FALSE,
            dest = "explore",
            help = paste(
                "also run unsupervised discovery over EVERY eligible channel,",
                "ignoring the population specification and the parent gate.",
                "Writes to <outdir>/explore/ and changes no existing output.",
                "Works standalone, with no --config at all"
            )
        ),
        optparse::make_option(
            "--explore-only",
            action = "store_true",
            default = FALSE,
            dest = "explore_only",
            help = paste(
                "run ONLY explore mode and skip the declared",
                "analysis. Implies --explore"
            )
        ),
        optparse::make_option(
            "--explore-k",
            type = "integer",
            default = 20L,
            dest = "explore_k",
            help = "metaclusters for explore mode [default %default]"
        ),
        optparse::make_option(
            "--explore-qc-k",
            type = "integer",
            default = 20L,
            dest = "explore_qc_k",
            help = paste(
                "merged clusters of the coarse QC clustering; the gate",
                "that removes debris and doublets judges their SOM",
                "nodes (--explore-grid squared) [default %default]"
            )
        ),
        optparse::make_option(
            "--explore-grid",
            type = "integer",
            default = 10L,
            dest = "explore_grid",
            help = "SOM grid side for explore mode [default %default]"
        ),
        optparse::make_option(
            "--explore-neighbors",
            type = "integer",
            default = 30L,
            dest = "explore_neighbors",
            help = "UMAP n_neighbors for the explore embedding [default %default]"
        ),
        optparse::make_option(
            "--explore-min-dist",
            type = "double",
            default = 0.1,
            dest = "explore_min_dist",
            help = paste(
                "UMAP min_dist for the explore embedding, separate from",
                "--min-dist [default %default]"
            )
        ),
        optparse::make_option(
            "--explore-cells-per-sample",
            type = "integer",
            default = 6000L,
            dest = "explore_cells_per_sample",
            help = "cells drawn per sample before the QC gate [default %default]"
        ),
        optparse::make_option(
            "--explore-max-cells",
            type = "integer",
            default = 150000L,
            dest = "explore_max_cells",
            help = "ceiling on cells across all samples [default %default]"
        ),
        optparse::make_option(
            "--explore-markers",
            type = "character",
            default = NULL,
            dest = "explore_markers",
            help = paste(
                "comma-separated channels to cluster on. Default is",
                "EVERY eligible channel including scatter and",
                "viability, which is what lets the QC gate find",
                "debris, dead cells and granulocytes"
            )
        ),
        optparse::make_option(
            "--explore-exclude",
            type = "character",
            default = NULL,
            dest = "explore_exclude",
            help = "comma-separated channels to drop from the explore features"
        ),
        optparse::make_option(
            "--no-explore-qc",
            action = "store_true",
            default = FALSE,
            dest = "no_explore_qc",
            help = paste(
                "skip the cluster-level QC gate and embed every single cell",
                "drawn, dead and CD45-negative cells included"
            )
        ),
        optparse::make_option(
            "--explore-keep-dead",
            action = "store_true",
            default = FALSE,
            dest = "explore_keep_dead",
            help = "keep the cluster the viability dye marks as dead"
        ),
        optparse::make_option(
            "--no-explore-equalise",
            action = "store_true",
            default = FALSE,
            dest = "no_explore_equalise",
            help = paste(
                "keep every gated cell instead of drawing the same",
                "number from each sample. Faster, but panel density",
                "in the by-group figure then reflects group size"
            )
        ),
        optparse::make_option(
            "--explore-min-retained",
            type = "double",
            default = 0.05,
            dest = "explore_min_retained",
            help = paste(
                "if the QC gate would keep less than this fraction,",
                "ignore it and flag the run: the markers are likelier",
                "mis-named than the data bad [default %default]"
            )
        ),
        optparse::make_option(
            "--no-explore-spec",
            action = "store_true",
            default = FALSE,
            dest = "no_explore_spec",
            help = paste(
                "skip the draft population specification explore mode",
                "writes from its clusters"
            )
        ),
        # The only flag that lets the two analyses use each other's results. Off
        # by default, so that each can serve as a check on the other.
        optparse::make_option(
            "--maybe-learn",
            action = "store_true",
            default = FALSE,
            dest = "maybe_learn",
            help = paste(
                "with --explore, let the two analyses inform each other. The",
                "declared run lends explore its per-sample thresholds, its",
                "staining QC verdicts and its batch/group confounding",
                "verdict, so clusters are named against the declared cuts",
                "(controls and overrides included) rather than cuts explore",
                "places on each sample's cells itself; explore lends the",
                "declared run spec_gaps.csv, naming populations that span",
                "several clusters and clusters no population covers. WITHOUT",
                "this flag the two are computed in complete isolation and",
                "neither sees the other"
            )
        ),

        optparse::make_option(
            "--explain-clusters",
            action = "store_true",
            default = FALSE,
            dest = "explain_clusters",
            help = paste(
                "for each cluster the population spec does not",
                "describe, LEARN a two-marker gating strategy that",
                "selects it, and report precision/recall/F1 on cells",
                "held out of the fit. Turns \"cluster 7 matches",
                "nothing\" into a gate a cytometrist can draw.",
                "Requires --cluster. Descriptive only: proposes gates,",
                "never changes the scored populations"
            )
        ),
        optparse::make_option(
            "--explain-max-clusters",
            type = "integer",
            default = 4L,
            dest = "explain_max_clusters",
            help = paste(
                "ceiling on how many gating strategies to derive;",
                "the largest qualifying clusters are taken and the",
                "number skipped is logged [default %default]"
            )
        ),
        optparse::make_option(
            "--explain-max-depth",
            type = "integer",
            default = 4L,
            dest = "explain_max_depth",
            help = paste(
                "maximum gates in a learned strategy. More levels raise",
                "precision and cost recall; the search stops early when",
                "another gate does not earn its place [default %default]"
            )
        ),
        optparse::make_option(
            "--auto-subcluster-k",
            action = "store_true",
            default = FALSE,
            dest = "auto_subcluster_k",
            help = paste(
                "choose the subcluster count per population by mean",
                "silhouette instead of the fixed k. CHANGES the subcluster",
                "lettering in the multigraph overlay, so it is opt-in"
            )
        ),
        optparse::make_option(
            "--save-umap-model",
            type = "character",
            default = NULL,
            dest = "save_umap_model",
            help = paste(
                "write the trained UMAP model to this path so a later",
                "batch can be PROJECTED into the same embedding",
                "instead of moving every coordinate"
            )
        ),
        optparse::make_option(
            "--umap-model",
            type = "character",
            default = NULL,
            dest = "umap_model",
            help = paste(
                "project this run's cells into a previously saved",
                "model instead of embedding fresh. Right for adding",
                "more of the same kind of sample; wrong for a new",
                "panel or a new cell type, retrain instead"
            )
        ),
        # The dest must not start with "cofactor". `$` matches names of a list
        # partially, and optparse omits options whose default is NULL. With a
        # dest "cofactor_from_first_sample", `opt$cofactor` would return FALSE
        # from this flag, a cofactor of 0, and every threshold would be
        # infinite. The code that reads the option also uses exact indexing.
        optparse::make_option(
            "--per-marker-cofactor",
            action = "store_true",
            default = FALSE,
            dest = "per_marker_cofactor",
            help = paste(
                "one arcsinh cofactor per marker, from the spread of that",
                "marker's negative population, instead of one for the panel.",
                "Detectors differ many-fold in how wide their negatives are,",
                "and a channel-specific cofactor is the published",
                "recommendation for flow data. Changes every cut"
            )
        ),
        optparse::make_option(
            "--cofactor-from-all-events",
            action = "store_true",
            default = FALSE,
            dest = "all_events_cofactor",
            help = paste(
                "estimate the arcsinh cofactor over every event, debris",
                "included, as before. By default it is estimated on",
                "the scatter-gated single cells it is applied to"
            )
        ),
        optparse::make_option(
            "--cofactor-from-first-sample",
            action = "store_true",
            default = FALSE,
            dest = "first_sample_cofactor",
            help = paste(
                "derive the arcsinh cofactor from the first file only,",
                "as before. The default now takes the median of up to",
                "8 per-sample derivations, which changes derived",
                "numbers when samples disagree"
            )
        ),

        # ---- gate placement uncertainty --------------------------------------
        # On by default and additive: it appends columns and writes new files,
        # and never changes a reported threshold or frequency. Its RNG runs on a
        # saved and restored stream, so the embedding is unaffected, see
        # uncertainty.R.
        optparse::make_option(
            "--no-uncertainty",
            action = "store_true",
            default = FALSE,
            dest = "no_uncertainty",
            help = paste(
                "skip the gate placement uncertainty analysis.",
                "It costs a few seconds per sample and produces",
                "threshold_uncertainty.csv, uncertainty_budget.csv",
                "and two figures, plus uncertainty columns on the",
                "frequency and group comparison tables. The detection",
                "limits (lod_pct, loq_pct, detection) are computed in",
                "the same pass and are skipped with it"
            )
        ),
        optparse::make_option(
            "--uncertainty-boot",
            type = "integer",
            default = 100L,
            dest = "uncertainty_boot",
            help = paste(
                "bootstrap replicates per threshold. Below about 50 the",
                "standard uncertainty is itself noisy [default %default]"
            )
        ),
        optparse::make_option(
            "--uncertainty-max-events",
            type = "integer",
            default = 20000L,
            dest = "uncertainty_max_events",
            help = paste(
                "events per bootstrap replicate. Above this many",
                "parent events the replicates are an m-out-of-n",
                "bootstrap, and their spread is rescaled to the",
                "parent's size (cube-root rate for valley and tail",
                "cuts, square root for quantile cuts) [default %default]"
            )
        ),
        # The two clinical event-count conventions for rare populations. They
        # are flags rather than constants because the denominator that makes
        # them meaningful is set by the assay, not by this package.
        optparse::make_option(
            "--lod-events",
            type = "integer",
            default = 20L,
            dest = "lod_events",
            help = paste(
                "events below which a population is reported as below the",
                "limit of detection, and a marker with fewer events above its",
                "cut in every sample is named as positive nowhere. Expressed",
                "against the parent-gate events THIS run saw, so",
                "--max-events-per-file raises the limit in proportion",
                "[default %default]"
            )
        ),
        optparse::make_option(
            "--loq-events",
            type = "integer",
            default = 50L,
            dest = "loq_events",
            help = paste(
                "events below which a population is detected but not",
                "quantified. Roughly a 14% counting CV; the default",
                "--lod-events of 20 is roughly 22% [default %default]"
            )
        ),

        # ---- conformance against an accepted baseline ------------------------
        optparse::make_option(
            "--write-baseline",
            type = "character",
            default = NULL,
            dest = "write_baseline",
            help = paste(
                "after the run, write a conformance baseline to this",
                "path: per-marker threshold location and spread,",
                "per-population frequency, and the population",
                "specification. Does not end the run"
            )
        ),
        optparse::make_option(
            "--baseline",
            type = "character",
            default = NULL,
            dest = "baseline",
            help = paste(
                "test this run against a baseline written earlier and",
                "report specification_conformance.csv. Catches drift",
                "that moves the WHOLE cohort, which the within-run",
                "peer check in thresholds_used.csv cannot see"
            )
        ),
        optparse::make_option(
            "--fail-on-drift",
            action = "store_true",
            default = FALSE,
            dest = "fail_on_drift",
            help = paste(
                "exit non-zero when any marker or population fails",
                "conformance. For scheduled runs; the default reports",
                "and exits normally"
            )
        ),

        # ---- labels from another tool ----------------------------------------
        optparse::make_option(
            "--external-labels",
            type = "character",
            default = NULL,
            dest = "external_labels",
            help = paste(
                "CSV of cell labels from another tool (sample,",
                "event number within the FCS file counting from 1,",
                "label), for example a cyCONDOR clustering. Joined",
                "on the file's own event numbering, so it holds",
                "whatever --max-events-per-file or cleaning removed.",
                "Learns a gating strategy for each label and measures",
                "whether it holds on donors it was not fitted to.",
                "Also counts the cells that a model trained on the",
                "other donors would label differently"
            )
        ),
        optparse::make_option(
            "--external-max-labels",
            type = "integer",
            default = 6L,
            dest = "external_max_labels",
            help = paste(
                "ceiling on how many supplied labels to gate; the largest are",
                "taken and the number skipped is logged [default %default]"
            )
        ),
        optparse::make_option(
            "--transfer-max-donors",
            type = "integer",
            default = 8L,
            dest = "transfer_max_donors",
            help = paste(
                "ceiling on leave-one-donor-out folds. Every fold refits the",
                "whole strategy, so cost is one fit per donor per label. The",
                "subset is drawn at random, not taken as the largest donors,",
                "because a worst-donor score computed on the best-represented",
                "donors is optimistic [default %default]"
            )
        ),
        optparse::make_option(
            "--transfer-max-cells",
            type = "integer",
            default = 20000L,
            dest = "transfer_max_cells",
            help = paste(
                "ceiling on training cells per fold, stratified by label. The",
                "held-out donor is always scored in full [default %default]"
            )
        ),
        optparse::make_option(
            "--export-gates",
            action = "store_true",
            default = FALSE,
            dest = "export_gates",
            help = paste(
                "write learned gates as Gating-ML 2.0, on the analysis",
                "scale and named by the files' $PnN, and as a table",
                "of vertices in the linear units the FCS file stores,",
                "so they can be executed at the instrument or read by",
                "Cytobank, FlowRepository or FlowJo; and, per sample,",
                "the gates its declared populations were counted",
                "through, with its own cuts (declared_gates/)"
            )
        )
    )
}

#' Directory this package is installed in
#'
#' Recorded in the run manifest so a results folder can be traced back to the
#' code that produced it. As a script this resolved the `--file=` argument;
#' in a package the installed location is both simpler and more truthful.
#' @return the path of the folder; the working directory when the package is
#'   not installed.
#' @keywords internal
script_dir <- function() {
    p <- tryCatch(find.package("cyRAVEN"), error = function(e) NULL)
    p %||% getwd()
}

#' Which files an earlier run wrote, found below the input folder
#'
#' Results often lie inside the data folder, and every run writes FCS files.
#' With `--recursive` the next run would read them as further samples. A file
#' counts as an export when it lies in `filtered_fcs/`, `catalyst/` or `flowjo/`
#' beside a `run_manifest.txt`, or in `09_exports/` or `10_filtered_fcs/` beside
#' a `00_run/txt/run_manifest.txt`. Only folders below `dir` are looked at, so
#' an export folder given as `--dir` itself is read.
#' @param files paths of the files found
#' @param dir the `--dir` folder
#' @return logical vector, one per file
#' @keywords internal
is_cyraven_export <- function(files, dir) {
    root <- paste0(sub("/+$", "", dir), "/")
    vapply(
        files,
        function(f) {
            if (!startsWith(f, root)) {
                return(FALSE)
            }
            up <- strsplit(
                dirname(substring(f, nchar(root) + 1L)),
                "/",
                fixed = TRUE
            )[[1]]
            up <- up[nzchar(up)]
            for (i in which(up %in% c("filtered_fcs", "catalyst", "flowjo"))) {
                if (
                    file.exists(paste0(
                        root,
                        paste(
                            c(up[seq_len(i - 1L)], "run_manifest.txt"),
                            collapse = "/"
                        )
                    ))
                ) {
                    return(TRUE)
                }
            }
            # The same folders in the NN_step layout (R/output-layout.R), with
            # the manifest in 00_run/txt/.
            for (i in which(up %in% output_steps()[c("exports", "filtered")])) {
                if (
                    file.exists(paste0(
                        root,
                        paste(
                            c(
                                up[seq_len(i - 1L)],
                                "00_run",
                                "txt",
                                "run_manifest.txt"
                            ),
                            collapse = "/"
                        )
                    ))
                ) {
                    return(TRUE)
                }
            }
            FALSE
        },
        logical(1),
        USE.NAMES = FALSE
    )
}

#' Resolve the input file list and report what was skipped
#'
#' A file whose name contains ".fcs" but does not match the pattern, such as
#' "sample.fcs copy" or "sample.fcs.bak", is named in a warning together with
#' the option that includes it. Otherwise part of a cohort could be missing
#' without a message.
#' @param opt Named list of options. See build_option_list() for the full set.
#' @return a character vector of file paths; an error when there are none.
#' @keywords internal
resolve_input_files <- function(opt) {
    pat <- opt$pattern %||% "[.]fcs$"
    fs <- character(0)
    if (!is.null(opt$files)) {
        # From R several names come as a vector, on the command line with
        # commas.
        parts <- if (length(opt$files) > 1L || file.exists(opt$files)) {
            opt$files
        } else {
            trimws(strsplit(opt$files, ",")[[1]])
        }
        for (p in parts) {
            fs <- c(fs, if (grepl("[*?]", p)) Sys.glob(p) else p)
        }
    }
    if (!is.null(opt$dir)) {
        rec <- isTRUE(opt$recursive)
        fs <- c(
            fs,
            list.files(
                opt$dir,
                pattern = pat,
                ignore.case = TRUE,
                full.names = TRUE,
                recursive = rec
            )
        )
        # Anything that looks like an FCS file but did not match the pattern.
        all_f <- list.files(opt$dir, full.names = TRUE, recursive = rec)
        near <- setdiff(all_f[grepl("[.]fcs", all_f, ignore.case = TRUE)], fs)
        near <- near[!dir.exists(near)]
        if (length(near)) {
            log_msg(
                "WARNING: ",
                length(near),
                " file(s) contain '.fcs' but do not match --pattern '",
                pat,
                "' and were SKIPPED:"
            )
            for (n in utils::head(near, 10)) {
                log_msg("    ", basename(n))
            }
            if (length(near) > 10) {
                log_msg("    ... and ", length(near) - 10, " more")
            }
            log_msg(
                "  to include them, pass --pattern '[.]fcs( copy)?$' (or a ",
                "pattern of your own)"
            )
        }
        if (
            !rec && !length(fs) && length(list.dirs(opt$dir, recursive = FALSE))
        ) {
            log_msg(
                "NOTE: no files matched at the top level of --dir, but it ",
                "contains subdirectories, pass --recursive to search them"
            )
        }
    }
    fs <- unique(fs[file.exists(fs)])
    if (!is.null(opt$dir)) {
        own <- is_cyraven_export(fs, opt$dir)
        if (any(own)) {
            log_msg(
                "skipped ",
                sum(own),
                " FCS file(s) that an earlier cyRAVEN run wrote, in ",
                paste(
                    utils::head(unique(dirname(fs[own])), 3),
                    collapse = ", "
                ),
                if (length(unique(dirname(fs[own]))) > 3) ", ...",
                ". To analyse them, give their folder as --dir"
            )
            fs <- fs[!own]
        }
    }

    # Leave out acquisitions of the instrument setup. Single-stain controls are
    # often in the same folder as the samples. They contain one fluorophore and
    # no CD45 population, so they would form a panel of their own and fail the
    # staining QC. The default goes by the file name and is reported in the
    # log; --exclude '' turns it off.
    ex_pat <- if (is.null(opt$exclude)) {
        "compensation|single[ _-]?stain|comp[ _-]?control"
    } else {
        opt$exclude
    }
    if (nzchar(ex_pat)) {
        drop <- grepl(ex_pat, fs, ignore.case = TRUE)
        if (any(drop)) {
            log_msg(
                "excluded ",
                sum(drop),
                " file(s) matching --exclude '",
                ex_pat,
                "':"
            )
            for (n in utils::head(basename(fs[drop]), 5)) {
                log_msg("    ", n)
            }
            if (sum(drop) > 5) {
                log_msg("    ... and ", sum(drop) - 5, " more")
            }
            fs <- fs[!drop]
        }
    }
    if (!length(fs)) {
        stop("no FCS files found, pass --files or --dir")
    }
    fs
}
