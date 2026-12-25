# Layout of the output folder
#
# A run writes about 180 files. Each file goes to
#   <outdir>/<NN_step>/<format>/<file>
# where NN_step is the part of the analysis that produced it (01_input,
# 02_gating, ...) and format is the extension of the file (csv, png, xml, ...).
# The two reports and the large files (.rds, .gz, .uwot, .RData) stay at the
# top.
#
# A step builds the path of each file with out_file(), a file.path() that puts a
# path inside the results folder in its place in the layout and creates the
# folder. Files are therefore in their step folder as soon as they are written.
# Everything that reads a results folder uses the same table (output_relpath());
# folders without this layout can still be read. organise_outputs() at the end
# of a run moves files that were written with a flat name, and the log lists
# them.

#' The step folders of a results folder
#'
#' Named by the part of the analysis that writes into them, numbered in the
#' order of the run.
#' @return named character vector, short key to folder name.
#' @keywords internal
output_steps <- function() {
    c(
        run = "00_run",
        input = "01_input",
        gating = "02_gating",
        qc = "03_qc",
        populations = "04_populations",
        clinical = "05_clinical",
        embedding = "06_embedding",
        counts = "07_counts",
        statistics = "08_statistics",
        exports = "09_exports",
        filtered = "10_filtered_fcs",
        explore = "11_explore",
        timepoints = "12_by_timepoint"
    )
}

#' Which step a file name belongs to
#'
#' The first pattern that matches the file's base name decides. A name no
#' pattern matches stays at the top of the results folder, so a file from an
#' unknown source is moved nowhere.
#' @return data.frame of `pattern` (regex on the base name) and `step` (key in
#'   [output_steps()]), in order of precedence.
#' @keywords internal
output_step_patterns <- function() {
    p <- function(step, ...) {
        data.frame(pattern = c(...), step = step, stringsAsFactors = FALSE)
    }
    rbind(
        p(
            "run",
            "^run_manifest[.]txt$",
            "^run_outputs[.]txt$",
            "^miflowcyt[.]md$",
            "^suggested_config_next_run[.]yaml$",
            "^spec_gaps[.]csv$",
            "^specification_changes[.]csv$",
            "^column_descriptions[.]txt$"
        ),
        p("exports", "[.]gatingml[.]xml$"),
        p(
            "counts",
            "^total_counts",
            "^absolute_counts",
            "^absolute_vs_share",
            "^calibration[.]csv$"
        ),
        p(
            "input",
            "^acquisition_",
            "^compensation_status",
            "^detector_settings",
            "^scatter_core",
            "^margin_",
            "^mass_events",
            "^panel_",
            "^fluorophore_database",
            "^single_stain_controls",
            "^spillover_(matrix|check|controls)",
            "^unmixing_",
            "^autofluorescence_",
            "^residual_spillover_",
            "^peacoqc_",
            "_spectral_reference_library[.]csv$"
        ),
        p(
            "gating",
            "^thresholds_",
            "^threshold_",
            "^gate_",
            "^gating_qc",
            "^recon_diagnostics",
            "^pair_(cuts|gates)",
            "^contour_(cuts|gates)",
            "^mass_cuts",
            "^mass_spillover_",
            "^spreading_",
            "^spread_positive",
            "^spillover_spreading",
            "^fmo_agreement",
            "^controls_refused",
            "^uncertainty_budget",
            "^frequency_uncertainty",
            "^detection_limits"
        ),
        p(
            "qc",
            "^staining_qc",
            "^lineage_",
            "^population_purity",
            "^unlabelled_cells",
            "^drift_over_time",
            "^batch_",
            "^marker_batch_drift",
            "^populations_by_batch",
            "^confounding_",
            "^anchor_",
            "^sample_ordination",
            "^shared_day_sensitivity",
            "^label_disagreement",
            "^manual_agreement",
            "^specification_conformance",
            "^design_feasibility"
        ),
        p(
            "statistics",
            "_stats(_[A-Za-z0-9]+)*[.](csv|png)$",
            "^statistical_methods",
            "^group_comparison",
            "^group_differences",
            "^normality_tests",
            "^parametric_tests",
            "^posthoc_tests",
            "^compositional_",
            "^paired_comparison",
            "^timepoint_",
            "^population_trajectories",
            "^clinical_association",
            "^clinical_variables_not_tested"
        ),
        p("clinical", "^clinical_", "^patient_metadata"),
        p(
            "embedding",
            "^cells_umap",
            "^umap_",
            "^unsupervised_clusters",
            "^cluster_gate",
            "^subcluster_",
            "^external_label_"
        ),
        p(
            "populations",
            "^population",
            "^definition_overlaps",
            "^overlap_resolution",
            "^functional_markers",
            "^marker_state",
            "^cohort_composition"
        )
    )
}

#' Folders a run writes into, and where each goes
#'
#' `mode` says how a folder's files are placed:
#' * `"grouped"`: `<step>/<format>/<folder>/<file>`, a set of files kept
#'   together inside a step (one figure per sample, say);
#' * `"own"`: `<step>/<format>/<file>`, a folder that is a step of its own;
#' * `"bundle"`: `<step>/<folder>/...` unchanged inside, for a folder that
#'   another program reads as it is (CATALYST, Spectre, cyCONDOR, FlowJo).
#' @return data.frame of `dir`, `step`, `mode`.
#' @keywords internal
output_dir_rules <- function() {
    data.frame(
        dir = c(
            "gating_qc",
            "unmixing_qc",
            "marker_umaps_by_group",
            "declared_gates",
            "filtered_fcs",
            "explore",
            "by_timepoint",
            "catalyst",
            "spectre",
            "cycondor",
            "flowjo"
        ),
        step = c(
            "gating",
            "input",
            "embedding",
            "exports",
            "filtered",
            "explore",
            "timepoints",
            "exports",
            "exports",
            "exports",
            "exports"
        ),
        mode = c(
            "grouped",
            "grouped",
            "grouped",
            "grouped",
            "own",
            "own",
            "own",
            "bundle",
            "bundle",
            "bundle",
            "bundle"
        ),
        stringsAsFactors = FALSE
    )
}

#' Which folder rule a flat folder name falls under
#'
#' A folder a multi-panel run writes once per panel carries `_panel_N`
#' (`marker_umaps_by_group_panel_1`) and goes where the plain one goes.
#' @param name folder names.
#' @return row numbers in [output_dir_rules()], NA for none.
#' @keywords internal
output_dir_rule <- function(name) {
    match(sub("_panel_[0-9]+$", "", name), output_dir_rules()$dir)
}

#' Whether a file stays at the top of the results folder
#'
#' The reports, and the per-cell and binary files a script loads directly.
#' @param name base name.
#' @return a logical vector, one value per element of `name`.
#' @keywords internal
output_stays_on_top <- function(name) {
    name %in%
        c("report.html", "explore_report.html") |
        grepl("[.](rds|gz|uwot|RData)$", name, ignore.case = TRUE)
}

#' The format folder of a file: its extension, lower case
#' @param name base name.
#' @return a character vector of folder names.
#' @keywords internal
output_format <- function(name) {
    e <- tolower(sub("^.*[.]", "", name))
    e[!grepl(".", name, fixed = TRUE)] <- "other"
    e[e == "yml"] <- "yaml"
    e
}

#' Where a file of a flat results folder goes in the layout
#'
#' @param rel paths relative to the results folder as the steps write them
#'   (`"gate_counts.csv"`, `"gating_qc/S1.png"`).
#' @return the paths in the layout. A path already in a step folder, and a
#'   name no rule covers, are returned unchanged.
#' @keywords internal
output_relpath <- function(rel) {
    steps <- output_steps()
    pats <- output_step_patterns()
    dirs <- output_dir_rules()
    vapply(
        rel,
        function(r) {
            parts <- strsplit(r, "/", fixed = TRUE)[[1]]
            parts <- parts[nzchar(parts)]
            if (!length(parts)) {
                return(r)
            }
            nm <- parts[length(parts)]
            if (grepl("^[0-9]{2}_", parts[1]) && parts[1] %in% steps) {
                return(r)
            }
            if (length(parts) == 1L) {
                # a folder of its own (gating_qc, explore, ...), not a file
                if (!is.na(output_dir_rule(nm))) {
                    return(r)
                }
                if (output_stays_on_top(nm)) {
                    return(r)
                }
                hit <- which(vapply(pats$pattern, grepl, logical(1), x = nm))
                if (!length(hit)) {
                    return(r)
                }
                return(paste(
                    steps[[pats$step[hit[1]]]],
                    output_format(nm),
                    nm,
                    sep = "/"
                ))
            }
            k <- output_dir_rule(parts[1])
            if (is.na(k)) {
                return(r)
            }
            st <- steps[[dirs$step[k]]]
            rest <- paste(parts[-1], collapse = "/")
            switch(
                dirs$mode[k],
                bundle = paste(st, r, sep = "/"),
                own = if (output_stays_on_top(nm)) {
                    nm
                } else {
                    paste(st, output_format(nm), rest, sep = "/")
                },
                paste(st, output_format(nm), r, sep = "/")
            )
        },
        character(1),
        USE.NAMES = FALSE
    )
}

#' The flat path a file in the layout was written under
#'
#' The inverse of [output_relpath()], so that code listing a results folder
#' can keep asking for `"gating_qc/"` or a name pattern whatever the layout.
#' @param phys paths relative to the results folder as they are on disk.
#' @return a character vector of relative paths.
#' @keywords internal
output_flat_relpath <- function(phys) {
    steps <- output_steps()
    dirs <- output_dir_rules()
    vapply(
        phys,
        function(p) {
            parts <- strsplit(p, "/", fixed = TRUE)[[1]]
            if (length(parts) < 3L || !parts[1] %in% steps) {
                return(p)
            }
            key <- names(steps)[match(parts[1], steps)]
            if (
                key == "exports" &&
                    parts[2] %in% dirs$dir[dirs$mode == "bundle"]
            ) {
                return(paste(parts[-1], collapse = "/"))
            }
            own <- dirs$dir[dirs$mode == "own" & dirs$step == key]
            rest <- paste(parts[-(1:2)], collapse = "/")
            if (length(own)) paste(own[1], rest, sep = "/") else rest
        },
        character(1),
        USE.NAMES = FALSE
    )
}

#' Find a file of a results folder, moved into the layout or not
#'
#' @param outdir the results folder.
#' @param rel flat relative paths, as the steps write them.
#' @return relative paths that exist on disk: the layout's when that file is
#'   there, otherwise `rel` unchanged (which may not exist).
#' @keywords internal
output_find <- function(outdir, rel) {
    if (!length(rel)) {
        return(character(0))
    }
    o <- output_relpath(rel)
    ifelse(o != rel & file.exists(file.path(outdir, o)), o, rel)
}

#' The full path of a results file, moved into the layout or not
#' @inheritParams output_find
#' @return the path, one string per element of `rel`.
#' @keywords internal
output_path <- function(outdir, rel) file.path(outdir, output_find(outdir, rel))

#' List a results folder as if it were flat
#'
#' Same arguments as [list.files()] for the parts used here, on the flat
#' paths, so a caller asking for `list.files(outdir, "^umap_.*[.]png$")` or
#' for the files of `gating_qc/` gets the same answer before and after
#' [organise_outputs()].
#' @param outdir the results folder.
#' @param pattern regex on the base name, or NULL.
#' @param dir a flat subfolder (`"gating_qc"`, `"by_timepoint/d0"`), or NULL
#'   for the top.
#' @param recursive include files in deeper flat folders.
#' @return flat relative paths below `dir`, sorted.
#' @keywords internal
output_list <- function(outdir, pattern = NULL, dir = NULL, recursive = FALSE) {
    if (!dir.exists(outdir)) {
        return(character(0))
    }
    phys <- list.files(outdir, recursive = TRUE)
    flat <- unique(output_flat_relpath(phys))
    if (!is.null(dir)) {
        pre <- paste0(sub("/+$", "", dir), "/")
        flat <- substring(flat[startsWith(flat, pre)], nchar(pre) + 1L)
    }
    if (!recursive) {
        flat <- flat[!grepl("/", flat, fixed = TRUE)]
    }
    if (!is.null(pattern)) {
        flat <- flat[grepl(pattern, basename(flat))]
    }
    sort(flat)
}

#' The flat subfolders of a flat folder, as list.dirs(recursive = FALSE)
#' @inheritParams output_list
#' @return a character vector of folder names.
#' @keywords internal
output_list_dirs <- function(outdir, dir) {
    f <- output_list(outdir, dir = dir, recursive = TRUE)
    f <- f[grepl("/", f, fixed = TRUE)]
    sort(unique(sub("/.*$", "", f)))
}

#' Move the files of a results folder into the layout
#'
#' Files a rule covers are moved to [output_relpath()]; a file already there
#' from an earlier run is replaced. Files no rule covers (a log written beside
#' the run, the user's own files) are left where they are, and so are files
#' older than `since`: a run killed before it could move its files leaves
#' them, and the next run should not present them as its own. Folders emptied
#' by the moves are removed.
#' @param outdir the results folder.
#' @param only a flat subfolder to organise alone (`"explore"`), or NULL for
#'   the whole folder.
#' @param since move only files modified at or after this time, or NULL for
#'   all.
#' @return the flat paths moved, invisibly.
#' @keywords internal
organise_outputs <- function(outdir, only = NULL, since = NULL) {
    if (!dir.exists(outdir)) {
        return(invisible(character(0)))
    }
    rel <- list.files(outdir, recursive = TRUE)
    steps <- output_steps()
    rel <- rel[!sub("/.*$", "", rel) %in% steps]
    if (!is.null(only)) {
        rel <- rel[startsWith(rel, paste0(only, "/"))]
    }
    if (!is.null(since)) {
        mt <- file.mtime(file.path(outdir, rel))
        rel <- rel[!is.na(mt) & mt >= since]
    }
    to <- output_relpath(rel)
    mv <- to != rel
    moved <- character(0)
    for (i in which(mv)) {
        dst <- file.path(outdir, to[i])
        dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
        ok <- file.rename(file.path(outdir, rel[i]), dst)
        if (!ok) {
            ok <- file.copy(
                file.path(outdir, rel[i]),
                dst,
                overwrite = TRUE,
                copy.date = TRUE
            ) &&
                file.remove(file.path(outdir, rel[i]))
        }
        if (ok) moved <- c(moved, rel[i])
    }
    # Folders the moves emptied, deepest first.
    d <- unique(dirname(moved))
    d <- d[d != "."]
    while (length(d)) {
        d <- unique(d[order(-nchar(d))])
        nxt <- character(0)
        for (x in d) {
            fd <- file.path(outdir, x)
            if (
                dir.exists(fd) &&
                    !length(list.files(fd, all.files = TRUE, no.. = TRUE))
            ) {
                unlink(fd, recursive = TRUE)
                if (dirname(x) != ".") nxt <- c(nxt, dirname(x))
            }
        }
        d <- nxt
    }
    invisible(moved)
}

#' A path in the results folder, in its place in the layout
#'
#' Used like [file.path()] for every file a run writes or reads in its
#' results folder. While a run is going (option `cyraven.output_root` set to
#' its `--outdir`), a path inside that folder is returned in its place in the
#' layout ([output_relpath()]) and its folder is created; any other path, and
#' every path outside a run, is returned as [file.path()] builds it.
#' @param ... path components, as for [file.path()].
#' @return the paths.
#' @keywords internal
out_file <- function(...) {
    p <- file.path(...)
    root <- getOption("cyraven.output_root")
    if (is.null(root) || !length(p)) {
        return(p)
    }
    pre <- paste0(root, "/")
    q <- gsub("/+", "/", p)
    hit <- startsWith(q, pre)
    if (!any(hit)) {
        return(p)
    }
    rel <- substring(q[hit], nchar(pre) + 1L)
    to <- output_relpath(rel)
    ch <- to != rel
    if (any(ch)) {
        np <- file.path(root, to[ch])
        for (d in unique(dirname(np))) {
            dir.create(d, recursive = TRUE, showWarnings = FALSE)
        }
        p[which(hit)[ch]] <- np
    }
    p
}

#' A folder of the results folder that holds files of one format
#'
#' For a folder whose files all have one format (`gating_qc/` of PNG pages,
#' `declared_gates/` of XML), or that another program reads as it is
#' (`catalyst/<panel>/`): its place in the layout during a run, as
#' [out_file()] would place a file of that format in it. The folder is not
#' created.
#' @param ... path components of the flat folder, as for [file.path()].
#' @param format the extension of its files, or NULL for a bundle folder.
#' @return the folder's path.
#' @keywords internal
out_dir <- function(..., format = NULL) {
    p <- file.path(...)
    root <- getOption("cyraven.output_root")
    if (is.null(root)) {
        return(p)
    }
    if (!length(p)) {
        return(p)
    }
    probe <- file.path(p, paste0(".probe.", format %||% "x"))
    pre <- paste0(root, "/")
    q <- gsub("/+", "/", probe)
    hit <- startsWith(q, pre)
    if (any(hit)) {
        to <- output_relpath(substring(q[hit], nchar(pre) + 1L))
        p[hit] <- file.path(root, dirname(to))
    }
    p
}

#' Set the results folder for out_file() for the rest of the calling function
#' @param outdir the run's `--outdir`.
#' @param envir the frame whose exit restores the previous value.
#' @return invisibly, the previous options.
#' @keywords internal
local_output_root <- function(outdir, envir = parent.frame()) {
    old <- options(
        cyraven.output_root = sub("/+$", "", gsub("/+", "/", outdir))
    )
    do.call(
        on.exit,
        list(substitute(options(o), list(o = old)), add = TRUE),
        envir = envir
    )
    invisible(old)
}
