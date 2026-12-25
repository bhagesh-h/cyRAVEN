# The embedding as parameters in FCS files for FlowJo
#
# Can be used as a function or as a script:
#   export_flowjo_fcs(cells, "output/flowjo")
#   Rscript -e 'cyRAVEN::export_flowjo_fcs(...)'
# The command-line block at the end runs only when Rscript runs this file
# directly (`sys.nframe() == 0L`).
#
# With UMAP-1 and UMAP-2 as parameters, clusters can be gated, back-gated and
# overlaid in FlowJo. The command line of FlowJo cannot compute a UMAP, so the
# embedding is computed here.
#
# FlowJo's CLR import (`-importCLR`) is not used. CLR values are probabilities
# between 0 and 1 and are scaled to a range of 4096 on import, while UMAP
# coordinates are any real numbers. A CLR file must also have one row per event
# of the sample file, and the embedding uses a subsample.
#
# Written to outdir:
#   <sample>.fcs           one per sample: markers + UMAP-1 + UMAP-2 +
#                          Population + SampleID + CohortID
#   _ALL_SAMPLES.fcs       every cell in one file; open this one first
#   _GROUP_<cohort>.fcs    one per study group
#   population_codes.csv   legend of the Population, CohortID and SampleID codes
#   samples.txt            list of the samples, which FlowJo's command line
#                          accepts to build a workspace without a template
#
# With one file per group, the groups can be overlaid in the Layout Editor
# without a gate on the CohortID channel.

# Columns that are metadata. Every other column is treated as a marker channel.
FLOWJO_META_COLS <- c(
    "patient_id",
    "sample_id",
    "population_label",
    "panel",
    "event_index",
    "file_event",
    "umap_1",
    "umap_2",
    "timepoint",
    "sex",
    "age_years",
    "cohort"
)

#' Write UMAP-annotated FCS files for FlowJo
#'
#' @param cells  data.frame/data.table of per-cell rows, or a path to
#'   cells_umap.csv. Requires sample_id, umap_1, umap_2, population_label.
#' @param outdir directory to create and write into.
#' @param concat also write the concatenated _ALL_SAMPLES.fcs.
#' @param groups also write one concatenated _GROUP_<level>.fcs per study group.
#' @param group_col column holding the study group. Defaults to `cohort`, the
#'   name the pipeline gives the grouping variable in cells_umap.csv; absent
#'   that column the group files are skipped with a note rather than failing,
#'   since an ungrouped run is legitimate.
#' @param log    message sink; the main pipeline passes its own log_msg so the
#'   export's progress lands in the same run log as everything else.
#' @return character vector of written FCS paths, invisibly.
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 2)
#' files <- export_flowjo_fcs(x$cells, tempfile("flowjo"))
#' basename(files)
#' @export
export_flowjo_fcs <- function(
    cells,
    outdir,
    concat = TRUE,
    groups = TRUE,
    group_col = "cohort",
    log = message
) {
    for (p in c("flowCore")) {
        if (!requireNamespace(p, quietly = TRUE)) {
            stop(
                "required package not installed: ",
                p,
                "\n  run: BiocManager::install(\"",
                p,
                "\")",
                call. = FALSE
            )
        }
    }

    if (is.character(cells) && length(cells) == 1L) {
        if (!file.exists(cells)) {
            stop(
                "cells file not found: ",
                cells,
                "\nRun the main pipeline first, this consumes its output.",
                call. = FALSE
            )
        }
        cells <- utils::read.csv(
            cells,
            check.names = FALSE,
            stringsAsFactors = FALSE
        )
    }
    cells <- as.data.frame(cells, stringsAsFactors = FALSE)

    if (!nrow(cells)) {
        stop("no cells to export", call. = FALSE)
    }

    required <- c("sample_id", "umap_1", "umap_2", "population_label")
    missing <- setdiff(required, names(cells))
    if (length(missing)) {
        stop(
            "cells is missing required column(s): ",
            paste(missing, collapse = ", "),
            call. = FALSE
        )
    }

    markers <- setdiff(names(cells), FLOWJO_META_COLS)
    # Drop columns that are not numeric; they would become NA in the matrix.
    markers <- markers[vapply(cells[markers], is.numeric, logical(1))]
    if (!length(markers)) {
        stop("no numeric marker columns found", call. = FALSE)
    }

    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

    # FCS files hold numbers only, so every category becomes an integer code
    # with a legend in a CSV. The levels are sorted, so that the codes are the
    # same in every run. Missing values get the level "unassigned". An NA code
    # would make the $PnR of the channel invalid and stop flowCore. This happens
    # for samples without a row in the patient table.
    code_of <- function(x) {
        x <- as.character(x)
        x[is.na(x) | !nzchar(trimws(x))] <- "unassigned"
        lv <- sort(unique(x))
        list(codes = match(x, lv), levels = lv)
    }

    pop <- code_of(cells$population_label)
    samp <- code_of(cells$sample_id)
    cohort <- if ("cohort" %in% names(cells)) {
        code_of(cells$cohort)
    } else {
        list(codes = rep(1L, nrow(cells)), levels = "unknown")
    }

    legend <- rbind(
        data.frame(
            channel = "Population",
            code = seq_along(pop$levels),
            label = pop$levels
        ),
        data.frame(
            channel = "SampleID",
            code = seq_along(samp$levels),
            label = samp$levels
        ),
        data.frame(
            channel = "CohortID",
            code = seq_along(cohort$levels),
            label = cohort$levels
        ),
        stringsAsFactors = FALSE
    )
    utils::write.csv(
        legend,
        out_file(outdir, "population_codes.csv"),
        row.names = FALSE
    )

    mat <- cbind(
        as.matrix(cells[, markers, drop = FALSE]),
        `UMAP-1` = cells$umap_1,
        `UMAP-2` = cells$umap_2,
        Population = pop$codes,
        SampleID = samp$codes,
        CohortID = cohort$codes
    )
    storage.mode(mat) <- "numeric"

    # FCS has no representation for NA/Inf, and leaving one in place fails the
    # same way an NA code does, an unwritable $PnR and a flowCore error that
    # names nothing useful. This is reachable whenever a run spans more than one
    # panel: the pipeline concatenates panels with rbindlist(fill = TRUE), so a
    # marker present in one panel and absent from another arrives as NA for the
    # other panel's cells. The affected channels and the count are named, and
    # the values are set to zero, so that the export does not fail.
    bad <- !is.finite(mat)
    if (any(bad)) {
        hit <- colnames(mat)[apply(bad, 2L, any)]
        log(
            "  WARNING ",
            sum(bad),
            " non-finite value(s) written as 0, in channel(s): ",
            paste(hit, collapse = ", ")
        )
        log(
            "          (typically a marker absent from one panel of a multi-panel run;",
            " those cells are NOT ",
            paste(hit, collapse = "/"),
            "-negative)"
        )
        mat[bad] <- 0
    }

    # $PnR is the channel's declared range. flowCore defaults it to the data
    # max, which for a categorical code channel would make FlowJo autoscale the
    # axis to 13 and render every population on top of the axis label. Declaring
    # ranges explicitly keeps the code channels legible and gives the UMAP axes
    # a little padding so points do not sit on the plot border.
    build_frame <- function(sub_mat, sample_name) {
        mins <- apply(sub_mat, 2, min, na.rm = TRUE)
        maxs <- apply(sub_mat, 2, max, na.rm = TRUE)
        # apply(min) over an all-NA or zero-row column returns +/-Inf, which is
        # as unwritable as NA. Cannot happen once the non-finite sweep above has
        # run, but $PnR is not worth betting a whole run on.
        mins[!is.finite(mins)] <- 0
        maxs[!is.finite(maxs)] <- 1
        pad <- (maxs - mins) * 0.02
        pad[!is.finite(pad) | pad == 0] <- 1

        params <- data.frame(
            name = colnames(sub_mat),
            desc = colnames(sub_mat),
            range = maxs - mins + 2 * pad,
            minRange = mins - pad,
            maxRange = maxs + pad,
            stringsAsFactors = FALSE
        )
        rownames(params) <- sprintf("$P%d", seq_len(ncol(sub_mat)))

        flowCore::flowFrame(
            exprs = sub_mat,
            parameters = methods::new("AnnotatedDataFrame", data = params),
            description = list(
                `$FIL` = paste0(sample_name, ".fcs"),
                `GUID` = sample_name,
                `$SRC` = sample_name,
                `EXPORTED` = "export_flowjo_fcs.R"
            )
        )
    }

    safe_name <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)

    sample_paths <- character(0)
    for (s in samp$levels) {
        idx <- cells$sample_id == s
        if (!any(idx)) {
            next
        }
        path <- out_file(outdir, paste0(safe_name(s), ".fcs"))
        suppressWarnings(flowCore::write.FCS(
            build_frame(mat[idx, , drop = FALSE], s),
            path
        ))
        sample_paths <- c(sample_paths, path)
    }

    group_paths <- character(0)
    if (isTRUE(groups)) {
        if (!group_col %in% names(cells)) {
            log(
                "  NOTE no '",
                group_col,
                "' column, per-group FCS files skipped"
            )
        } else {
            gv <- as.character(cells[[group_col]])
            # Cells of a patient without a match have NA here. They get a file
            # of their own.
            gv[is.na(gv) | !nzchar(trimws(gv))] <- "unassigned"
            lv <- sort(unique(gv))
            # One level means the group file would be a byte-for-byte copy of
            # _ALL_SAMPLES under a different name.
            if (length(lv) < 2L) {
                log(
                    "  NOTE only one '",
                    group_col,
                    "' level (",
                    lv,
                    "), per-group FCS files skipped, _ALL_SAMPLES.fcs already is it"
                )
            } else {
                for (g in lv) {
                    idx <- gv == g
                    if (!any(idx)) {
                        next
                    }
                    path <- out_file(
                        outdir,
                        paste0("_GROUP_", safe_name(g), ".fcs")
                    )
                    suppressWarnings(flowCore::write.FCS(
                        build_frame(
                            mat[idx, , drop = FALSE],
                            paste0("GROUP ", g)
                        ),
                        path
                    ))
                    group_paths <- c(group_paths, path)
                    log(
                        "  group '",
                        g,
                        "': ",
                        sum(idx),
                        " cells -> ",
                        basename(path)
                    )
                }
            }
        }
    }

    all_path <- character(0)
    if (isTRUE(concat)) {
        all_path <- out_file(outdir, "_ALL_SAMPLES.fcs")
        suppressWarnings(flowCore::write.FCS(
            build_frame(mat, "ALL_SAMPLES"),
            all_path
        ))
    }

    # Order is deliberate, FlowJo opens samples in list order, so the pooled
    # embedding lands first, the groups next (they are what the overlay is built
    # from), and the individual samples last.
    written <- c(all_path, group_paths, sample_paths)

    writeLines(
        normalizePath(written, winslash = "/", mustWork = FALSE),
        out_file(outdir, "samples.txt")
    )

    log(
        "wrote ",
        length(written),
        " FlowJo FCS file(s) to ",
        outdir,
        " (",
        nrow(mat),
        " cells, ",
        length(markers) + 5L,
        " parameters): ",
        length(all_path),
        " pooled, ",
        length(group_paths),
        " group, ",
        length(sample_paths),
        " per-sample"
    )
    log(
        "  open _ALL_SAMPLES.fcs, plot UMAP-1 vs UMAP-2; ",
        "decode Population/SampleID/CohortID with population_codes.csv"
    )
    if (length(group_paths)) {
        log(
            "  overlay the _GROUP_*.fcs files in the Layout Editor to compare cohorts"
        )
    }

    invisible(written)
}

# --- command-line entry point ------------------------------------------------
# sys.nframe() is 0 only under `Rscript this-file.R`; source() runs the file
# inside a call frame, so this block stays inert when the pipeline imports it.
if (sys.nframe() == 0L) {
    opts <- optparse::parse_args(optparse::OptionParser(
        option_list = list(
            optparse::make_option(
                "--cells",
                type = "character",
                default = "results/cells_umap.csv",
                help = "cells_umap.csv produced by run_cyraven() [%default]"
            ),
            optparse::make_option(
                "--outdir",
                type = "character",
                default = "output/flowjo",
                help = "directory to write FCS files into [%default]"
            ),
            # dest is set explicitly, because a wrong guess of the name that
            # optparse derives from a flag with a dash would make --no-concat
            # have no effect.
            optparse::make_option(
                "--no-concat",
                action = "store_true",
                default = FALSE,
                dest = "no_concat",
                help = "skip the concatenated _ALL_SAMPLES.fcs"
            ),
            optparse::make_option(
                "--no-groups",
                action = "store_true",
                default = FALSE,
                dest = "no_groups",
                help = "skip the per-group _GROUP_<cohort>.fcs files"
            ),
            optparse::make_option(
                "--group-col",
                type = "character",
                default = "cohort",
                dest = "group_col",
                help = "column defining the study group [%default]"
            )
        )
    ))

    export_flowjo_fcs(
        opts$cells,
        opts$outdir,
        concat = !isTRUE(opts$no_concat),
        groups = !isTRUE(opts$no_groups),
        group_col = opts$group_col
    )
}

#' Every gated event's labels, without an embedding
#'
#' One row per CD45+ event of every sample: its sample, its number in the FCS
#' file (`file_event`, the same numbering `cells_umap.csv` and
#' `--external-labels` use), its exclusive label, and one 0/1 column per
#' population. Written gzipped. Before this, a label for every gated event was
#' available only by embedding every cell (`--no-equalise` with very large
#' caps), which forces a UMAP of a million cells.
#'
#' @param pops per-sample scoring results.
#' @param gates per-sample gate objects.
#' @param reads per-sample read results (for `file_event`).
#' @param path output path, `.csv.gz`.
#' @return the number of rows written, invisibly.
#' @keywords internal
write_cell_labels <- function(pops, gates, reads, path) {
    con <- gzfile(path, "w")
    on.exit(close(con), add = TRUE)
    first <- TRUE
    n <- 0L
    pop_names <- unique(unlist(lapply(pops, function(P) names(P$scored$masks))))
    for (s in names(pops)) {
        P <- pops[[s]]
        m <- gates[[s]]$masks$cd45_pos
        if (is.null(m) || is.null(P$scored$labels)) {
            next
        }
        fe <- reads[[s]]$file_event
        idx <- which(m)
        d <- data.frame(
            sample_id = rep(s, length(idx)),
            file_event = if (length(fe) == length(m)) fe[idx] else NA_integer_,
            label = P$scored$labels[idx],
            stringsAsFactors = FALSE
        )
        for (nm in pop_names) {
            d[[nm]] <- if (is.null(P$scored$masks[[nm]])) {
                NA_integer_
            } else {
                as.integer(P$scored$masks[[nm]][idx])
            }
        }
        utils::write.table(
            d,
            con,
            sep = ",",
            row.names = FALSE,
            col.names = first,
            qmethod = "double"
        )
        first <- FALSE
        n <- n + nrow(d)
    }
    invisible(n)
}
