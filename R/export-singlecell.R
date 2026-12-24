# Gated cells for CATALYST, Spectre, cyCONDOR and other single-cell tools
#
# What each tool expects, taken from its code:
# * CATALYST 1.30.2, prepData(): FCS files, a panel table (fcs_colname, antigen,
#   marker_class) and a sample table (file_name, sample_id, condition,
#   patient_id). It transforms with arcsinh and does not compensate, so the
#   files hold compensated linear values and no matrix. It accepts one set of
#   channels, so a file holds only the marker channels that all its samples
#   share.
# * Spectre 1.3.0, read.files(): every .csv of one folder; it adds FileName and
#   FileNo. The sample table is therefore outside that folder. The files are not
#   compressed, because fread() needs a further package for that.
# * cyCONDOR 0.3.1, prep_fcd(): a list of class "flow_cytometry_dataframe". Its
#   slots are lists of tables with one row per cell, and check_IDs() needs the
#   same row names in every table. All functions read expr$orig, which holds
#   transformed values.
#
# The cells are the CD45+ events of every scored sample without the declared
# controls. The label is `population_label`, one per cell; a cell in two
# overlapping populations has one label and both 0/1 columns.
#
# Marker class: "type" for a marker that defines a declared population, "state"
# for one that only a functional block names, "none" for the rest. CATALYST
# clusters on "type" and tests "state". panel.csv can be edited.

#' One channel name for a marker whose files spell it differently
#'
#' Names that differ only in punctuation (`[[RB613]]-A` and `RB613-A`) are one
#' channel, and the shortest spelling stands for all. Otherwise the marker was
#' measured with different dyes or detectors, and its own name is used.
#'
#' @param ch channel names of one marker over the files
#' @param marker the marker
#' @return character; attribute `mixed` TRUE when the channels really differ
#' @keywords internal
common_channel <- function(ch, marker) {
    ch <- sort(unique(ch))
    mixed <- length(unique(tolower(gsub("[^A-Za-z0-9]", "", ch)))) > 1L
    structure(if (mixed) marker else ch[order(nchar(ch))][1], mixed = mixed)
}

#' The markers of a set of samples, with the channel and role of each
#'
#' @param reads per-sample reads, the samples of one panel
#' @param spec resolved population specification
#' @param blocks functional blocks
#' @param tr the panel's transform, see [make_transform()]
#' @return data.frame: `fcs_colname`, `antigen`, `marker_class`, `cofactor` (NA
#'   unless the transform is arcsinh), `n_files` carrying the marker, and
#'   `mixed`, TRUE when files measured it on different channels. See
#'   [common_channel()]
#' @keywords internal
export_marker_table <- function(reads, spec = NULL, blocks = NULL, tr = NULL) {
    ch <- lapply(reads, function(r) {
        stats::setNames(
            read_pnn(r)[unlist(r$marker_cols)],
            names(r$marker_cols)
        )
    })
    mk <- unique(unlist(lapply(ch, names), use.names = FALSE))
    on <- lapply(stats::setNames(mk, mk), function(m) {
        common_channel(
            unlist(
                lapply(ch, function(x) if (m %in% names(x)) x[[m]]),
                use.names = FALSE
            ),
            m
        )
    })
    type <- spec_marker_names(spec)
    state <- unlist(lapply(blocks, `[[`, "markers"), use.names = FALSE)
    out <- data.frame(
        fcs_colname = vapply(mk, function(m) as.character(on[[m]]), ""),
        antigen = mk,
        marker_class = ifelse(
            mk %in% type,
            "type",
            ifelse(mk %in% state, "state", "none")
        ),
        cofactor = if (identical(tr$method, "arcsinh")) {
            vapply(mk, function(m) as.numeric(tr$cofactor_of(m)), 0)
        } else {
            NA_real_
        },
        n_files = vapply(
            mk,
            function(m) {
                sum(vapply(ch, function(x) m %in% names(x), logical(1)))
            },
            0L
        ),
        mixed = vapply(mk, function(m) attr(on[[m]], "mixed"), logical(1)),
        stringsAsFactors = FALSE,
        row.names = NULL
    )
    out
}

#' One sample's CD45+ cells, linear and transformed
#'
#' Linear values are read from the original file and compensated as the run
#' compensated them. Transformed values are the run's own where it kept them and
#' are computed from the linear ones for markers no gate uses.
#'
#' @param rd the sample's read
#' @param gate its gate object
#' @param pop its scoring result
#' @param tr the panel's transform
#' @param markers result of [export_marker_table()]
#' @param umap optional data.frame with `file_event`, `umap_1`, `umap_2`
#' @param external,cap see [filtered_source_frame()]
#' @return list(ff, rows, linear, transformed, cells), `cells` with one row per
#'   event: `file_event`, `population`, `umap_1`, `umap_2`, and `masks`, a 0/1
#'   matrix with one column per population
#' @keywords internal
export_sample_cells <- function(
    rd,
    gate,
    pop,
    tr,
    markers,
    umap = NULL,
    external = NULL,
    cap = FALSE
) {
    if (is.null(rd$path) || !file.exists(rd$path)) {
        stop("original file not found")
    }
    src <- filtered_source_frame(
        rd$path,
        "compensated",
        external,
        cap,
        unique(c(unname(rd$marker_cols), unname(unlist(rd$scatter_cols)))),
        platform = rd$platform %||% "fluorescence"
    )
    if (!identical(src$compensation, rd$compensation)) {
        stop(
            "the export would hold values the run did not use (",
            src$compensation,
            "; the run: ",
            rd$compensation,
            ")"
        )
    }
    within <- which(gate$masks$cd45_pos)
    rows <- rd$file_event[within]
    ex <- flowCore::exprs(src$ff)
    # Positions, not names: the same marker's channel can be spelt differently.
    lin <- vapply(
        markers$antigen,
        function(m) {
            if (m %in% names(rd$marker_cols)) {
                as.numeric(ex[rows, rd$marker_cols[[m]]])
            } else {
                rep(NA_real_, length(rows))
            }
        },
        numeric(length(rows))
    )
    lin <- matrix(lin, length(rows), dimnames = list(NULL, markers$antigen))
    trans <- lin
    for (m in markers$antigen) {
        trans[, m] <- if (m %in% colnames(pop$tmat)) {
            pop$tmat[within, m]
        } else {
            tryCatch(as.numeric(tr$fn(lin[, m], m)), error = function(e) {
                rep(NA_real_, nrow(lin))
            })
        }
    }
    cells <- data.frame(
        file_event = rows,
        population = as.character(pop$scored$labels[within]),
        stringsAsFactors = FALSE
    )
    i <- if (is.null(umap)) {
        rep(NA_integer_, length(rows))
    } else {
        match(rows, umap$file_event)
    }
    cells$umap_1 <- if (is.null(umap)) NA_real_ else umap$umap_1[i]
    cells$umap_2 <- if (is.null(umap)) NA_real_ else umap$umap_2[i]
    masks <- vapply(
        pop$scored$masks,
        function(k) as.integer(k[within]),
        integer(length(rows))
    )
    masks <- matrix(
        masks,
        length(rows),
        dimnames = list(NULL, names(pop$scored$masks))
    )
    list(
        ff = src$ff,
        rows = rows,
        linear = lin,
        transformed = trans,
        cells = cells,
        masks = masks
    )
}

#' Build a SingleCellExperiment laid out as CATALYST expects
#'
#' Cells in columns, markers in rows. Assay `counts` holds linear compensated
#' values and `exprs` the run's transformed values. `rowData`, `colData`,
#' `experiment_info`, `cluster_codes` and the cofactors follow what
#' `CATALYST::prepData()` and `CATALYST::cluster()` write, so CATALYST's plots
#' and diffcyt accept the object. The gated labels are the clustering
#' `"population"`: pass `k = "population"`. `colData` holds the same labels by
#' name, in `population`.
#'
#' Needs the Bioconductor package SingleCellExperiment.
#'
#' @param linear,transformed matrices with markers in rows and cells in columns
#' @param cells data.frame with one row per cell: `sample_id`, `population`,
#'   `file_event`, and optionally `umap_1`, `umap_2`
#' @param markers data.frame: `fcs_colname`, `antigen`, `marker_class`,
#'   `cofactor`
#' @param samples data.frame with one row per sample: `sample_id` and any
#'   further sample variables, such as `condition` and `patient_id`. A factor
#'   keeps the order of its levels; other columns take their order of appearance
#' @return a SingleCellExperiment
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' markers <- c("CD3", "CD4", "CD8", "CD19", "CD14", "CD38")
#' transformed <- t(as.matrix(x$cells[, markers]))
#' linear <- transformed
#' for (m in markers) {
#'     linear[m, ] <- x$transform$inv(transformed[m, ], m)
#' }
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
#'     as_sce(
#'         linear,
#'         transformed,
#'         cells = data.frame(
#'             sample_id = x$cells$sample_id,
#'             population = x$cells$population_label,
#'             file_event = x$cells$event_index
#'         ),
#'         markers = data.frame(
#'             fcs_colname = markers,
#'             antigen = markers,
#'             marker_class = "type",
#'             cofactor = as.numeric(x$transform$params$cofactor)
#'         ),
#'         samples = data.frame(
#'             sample_id = x$samples$sample_id,
#'             condition = x$samples$cohort,
#'             patient_id = x$samples$patient_id
#'         )
#'     )
#' }
#' @export
as_sce <- function(linear, transformed, cells, markers, samples) {
    if (
        !requireNamespace("SingleCellExperiment", quietly = TRUE) ||
            !requireNamespace("S4Vectors", quietly = TRUE)
    ) {
        stop(
            "as_sce() needs the Bioconductor package SingleCellExperiment",
            call. = FALSE
        )
    }
    if (
        !identical(dim(linear), dim(transformed)) ||
            ncol(linear) != nrow(cells) ||
            nrow(linear) != nrow(markers)
    ) {
        stop(
            "as_sce(): matrices, cells and markers do not describe the same ",
            "data",
            call. = FALSE
        )
    }
    if (!all(cells$sample_id %in% samples$sample_id)) {
        stop(
            "as_sce(): a cell's sample is missing from `samples`",
            call. = FALSE
        )
    }
    ids <- as.character(samples$sample_id)
    samples[] <- lapply(samples, function(v) {
        if (is.factor(v)) {
            droplevels(v)
        } else {
            factor(as.character(v), levels = unique(as.character(v)))
        }
    })
    at <- match(cells$sample_id, ids)
    pops <- sort(unique(cells$population))
    cd <- S4Vectors::DataFrame(
        lapply(samples, function(v) v[at]),
        row.names = NULL
    )
    cd$cluster_id <- factor(
        match(cells$population, pops),
        levels = seq_along(pops)
    )
    # cluster_codes, which names the codes, is lost on most conversions.
    cd$population <- factor(cells$population, levels = pops)
    cd$file_event <- as.integer(cells$file_event)
    ei <- data.frame(
        samples,
        n_cells = as.integer(tabulate(at, length(ids))),
        check.names = FALSE,
        row.names = NULL
    )
    row <- S4Vectors::DataFrame(
        channel_name = markers$fcs_colname,
        marker_name = markers$antigen,
        marker_class = factor(
            markers$marker_class,
            levels = c("type", "state", "none")
        ),
        row.names = markers$antigen
    )
    dimnames(linear) <- dimnames(transformed) <- list(markers$antigen, NULL)
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = linear, exprs = transformed),
        rowData = row,
        colData = cd,
        metadata = list(
            experiment_info = ei,
            chs_by_fcs = matrix(
                TRUE,
                nrow(markers),
                length(ids),
                dimnames = list(markers$antigen, ids)
            ),
            cluster_codes = data.frame(
                population_id = factor(seq_along(pops)),
                population = factor(pops, levels = pops)
            )
        )
    )
    if (!is.null(cells$umap_1) && any(is.finite(cells$umap_1))) {
        SingleCellExperiment::reducedDim(sce, "UMAP") <-
            matrix(
                c(cells$umap_1, cells$umap_2),
                ncol = 2,
                dimnames = list(NULL, c("UMAP1", "UMAP2"))
            )
    }
    # CATALYST reads the cofactor to undo or repeat its arcsinh. Under another
    # transform there is none, and one left here would be applied wrongly.
    if (all(is.finite(markers$cofactor))) {
        im <- SingleCellExperiment::int_metadata(sce)
        im$cofactor <- stats::setNames(
            as.numeric(markers$cofactor),
            markers$fcs_colname
        )
        SingleCellExperiment::int_metadata(sce) <- im
    }
    sce
}

#' Build the object cyCONDOR works on
#'
#' A list of class `flow_cytometry_dataframe`, laid out as
#' `cyCONDOR::prep_fcd()` returns it, with every cell in the same row of every
#' table:
#' * `expr$orig`: the transformed values, markers in columns.
#' * `anno$cell_anno`: `expfcs_filename`, the columns of `samples` and
#'   `file_event`.
#' * `clustering$cyRAVEN`: the gated label, in `metaclusters`. Pass
#'   `cluster_slot = "cyRAVEN"` and `cluster_var = "metaclusters"`.
#' * `umap$cyRAVEN`: the run's UMAP, when every cell has coordinates. cyCONDOR
#'   needs one row per cell in every table, so with fewer the coordinates are
#'   columns `umap_1` and `umap_2` of `cell_anno` instead.
#'
#' Nothing from cyCONDOR is needed to build it.
#'
#' @param transformed matrix of transformed values with markers in rows, named,
#'   and cells in columns
#' @param cells,samples see [as_sce()]. `samples` may carry `expfcs_filename`,
#'   the name of the sample's FCS file; without it the sample's name is used
#' @param transform name of the transform the values went through, kept in
#'   `extras$prep_param`
#' @return list of class `flow_cytometry_dataframe`
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' fcd <- as_fcd(
#'     t(as.matrix(x$cells[, c("CD3", "CD4", "CD8", "CD19", "CD14")])),
#'     cells = data.frame(
#'         sample_id = x$cells$sample_id,
#'         population = x$cells$population_label,
#'         file_event = x$cells$event_index
#'     ),
#'     samples = data.frame(
#'         sample_id = x$samples$sample_id,
#'         condition = x$samples$cohort,
#'         patient_id = x$samples$patient_id
#'     )
#' )
#' class(fcd)
#' names(fcd)
#' @export
as_fcd <- function(transformed, cells, samples, transform = NULL) {
    if (is.null(rownames(transformed)) || ncol(transformed) != nrow(cells)) {
        stop(
            "as_fcd(): needs one column per cell and the markers as row names",
            call. = FALSE
        )
    }
    if (!all(cells$sample_id %in% samples$sample_id)) {
        stop(
            "as_fcd(): a cell's sample is missing from `samples`",
            call. = FALSE
        )
    }
    id <- paste(cells$sample_id, cells$file_event, sep = "_")
    if (anyDuplicated(id)) {
        stop("as_fcd(): an event is listed twice", call. = FALSE)
    }
    if (is.null(samples$expfcs_filename)) {
        samples$expfcs_filename <- samples$sample_id
    }
    samples <- samples[c(
        "expfcs_filename",
        setdiff(names(samples), "expfcs_filename")
    )]
    samples[] <- lapply(samples, function(v) {
        if (is.factor(v)) {
            droplevels(v)
        } else {
            factor(as.character(v), levels = unique(as.character(v)))
        }
    })
    anno <- samples[
        match(cells$sample_id, as.character(samples$sample_id)),
        ,
        drop = FALSE
    ]
    anno$file_event <- as.integer(cells$file_event)
    rownames(anno) <- id
    expr <- as.data.frame(t(transformed), optional = TRUE)
    rownames(expr) <- id
    fcd <- list(
        expr = list(orig = expr),
        anno = list(cell_anno = anno),
        clustering = list(
            cyRAVEN = data.frame(
                metaclusters = factor(
                    cells$population,
                    levels = sort(unique(cells$population))
                ),
                Description = "cyRAVEN gates",
                row.names = id,
                stringsAsFactors = FALSE
            )
        )
    )
    n_umap <- if (is.null(cells$umap_1)) 0L else sum(is.finite(cells$umap_1))
    if (n_umap == nrow(cells)) {
        fcd$umap <- list(
            cyRAVEN = matrix(
                c(cells$umap_1, cells$umap_2),
                ncol = 2,
                dimnames = list(id, c("UMAP1", "UMAP2"))
            )
        )
    } else if (n_umap) {
        fcd$anno$cell_anno$umap_1 <- cells$umap_1
        fcd$anno$cell_anno$umap_2 <- cells$umap_2
    }
    fcd$extras <- list(
        prep_param = list(
            prep_function = "cyRAVEN",
            transformation = transform,
            version = as.character(utils::packageVersion("cyRAVEN"))
        )
    )
    structure(fcd, class = "flow_cytometry_dataframe")
}

#' Write the gated cells for CATALYST, Spectre and cyCONDOR
#'
#' One folder per panel. `catalyst/<panel>/` holds `fcs/<sample>.fcs`,
#' `panel.csv`, `md.csv` and, when SingleCellExperiment is installed,
#' `cyraven_sce.rds` (see [as_sce()]). `spectre/<panel>/` holds
#' `data/<sample>.csv` and `sample_table.csv`. `cycondor/<panel>/` holds
#' `cyraven_fcd.rds` (see [as_fcd()]).
#'
#' CATALYST's files and the cyCONDOR object hold only the markers every sample
#' carries; Spectre's hold all, with empty values where a sample lacks one. A
#' marker whose channel is named differently between files gets one name, see
#' [common_channel()].
#'
#' @param reads,gates,pops per-sample reads, gate objects and scoring results
#' @param transforms transforms per panel
#' @param panel_of named vector, sample to panel
#' @param outdir the run's output directory
#' @param catalyst,spectre,cycondor which outputs to write
#' @param spec,blocks resolved population specification and functional blocks
#' @param samples data.frame with one row per sample: `sample_id`, `condition`,
#'   `patient_id`, and optionally `batch` and `timepoint`
#' @param umap named list per panel of data.frames with `sample_id`,
#'   `file_event`, `umap_1`, `umap_2`
#' @param external,cap see [export_filtered_fcs()]
#' @return data.frame with one row per panel and output: folder, samples, cells,
#'   markers, invisibly
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 4)
#' out <- tempfile("single_cell")
#' export_single_cell(
#'     x$reads,
#'     x$gates,
#'     x$pops,
#'     list(panel_1 = x$transform),
#'     x$panel_of,
#'     out,
#'     spec = x$spec,
#'     samples = x$samples
#' )
#' list.files(out, recursive = TRUE)
#' @export
export_single_cell <- function(
    reads,
    gates,
    pops,
    transforms,
    panel_of,
    outdir,
    catalyst = TRUE,
    spectre = FALSE,
    spec = NULL,
    blocks = NULL,
    samples = NULL,
    umap = NULL,
    external = NULL,
    cap = FALSE,
    cycondor = FALSE
) {
    ids <- intersect(names(pops), names(gates))
    if (!is.null(samples)) {
        ids <- intersect(samples$sample_id, ids)
    }
    if (!length(ids) || !(catalyst || spectre || cycondor)) {
        return(invisible(NULL))
    }
    if (is.null(samples)) {
        samples <- data.frame(
            sample_id = ids,
            condition = "all",
            patient_id = ids,
            stringsAsFactors = FALSE
        )
    }
    samples <- samples[match(ids, samples$sample_id), , drop = FALSE]
    safe <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)
    stem <- stats::setNames(make.unique(safe(ids), sep = "_"), ids)
    have_sce <- catalyst &&
        requireNamespace("SingleCellExperiment", quietly = TRUE)
    done <- list()
    for (p in unique(unname(panel_of[ids]))) {
        sid <- ids[panel_of[ids] == p]
        tr <- transforms[[p]]
        mk <- export_marker_table(reads[sid], spec, blocks, tr)
        if (any(mk$mixed)) {
            log_msg(
                "  WARNING ",
                p,
                ": ",
                paste(mk$antigen[mk$mixed], collapse = ", "),
                " measured on different channels in different files. Exported ",
                "under the marker's name; the values are not comparable ",
                "between those files"
            )
        }
        shared <- mk$n_files == length(sid)
        if ((catalyst || cycondor) && any(!shared)) {
            log_msg(
                "  NOTE ",
                p,
                ": ",
                paste(mk$antigen[!shared], collapse = ", "),
                " not stained in every sample, left out of ",
                paste(
                    c("the CATALYST files", "the cyCONDOR object")[c(
                        catalyst,
                        cycondor
                    )],
                    collapse = " and "
                )
            )
        }
        cdir <- out_dir(outdir, "catalyst", safe(p))
        sdir <- out_dir(outdir, "spectre", safe(p))
        odir <- out_dir(outdir, "cycondor", safe(p))
        if (catalyst) {
            dir.create(
                file.path(cdir, "fcs"),
                recursive = TRUE,
                showWarnings = FALSE
            )
        }
        if (spectre) {
            dir.create(
                file.path(sdir, "data"),
                recursive = TRUE,
                showWarnings = FALSE
            )
        }
        all_masks <- unique(unlist(lapply(pops[sid], function(x) {
            names(x$scored$masks)
        })))
        # The objects' matrices are filled in place: joining per-sample pieces
        # afterwards held several copies of every cell at once.
        n_max <- sum(vapply(gates[sid], function(g) sum(g$masks$cd45_pos), 0))
        lin_all <- if (have_sce) matrix(NA_real_, sum(shared), n_max)
        trans_all <- if (have_sce || cycondor) {
            matrix(
                NA_real_,
                sum(shared),
                n_max,
                dimnames = list(mk$antigen[shared], NULL)
            )
        }
        cells <- list()
        wrote <- character(0)
        n_cells <- 0L
        for (s in sid) {
            # Whole files are read here, and after a large earlier step R waits
            # long before it collects.
            x <- ff <- tab <- NULL
            gc()
            um <- umap[[p]]
            um <- if (!is.null(um)) um[um$sample_id == s, , drop = FALSE]
            x <- tryCatch(
                export_sample_cells(
                    reads[[s]],
                    gates[[s]],
                    pops[[s]],
                    tr,
                    mk,
                    um,
                    external,
                    cap
                ),
                error = function(e) {
                    log_msg(
                        "  WARNING ",
                        s,
                        " not exported: ",
                        conditionMessage(e)
                    )
                    NULL
                }
            )
            if (is.null(x)) {
                next
            }
            if (!length(x$rows)) {
                log_msg("  NOTE ", s, ": no CD45+ cells, not exported")
                next
            }
            at <- n_cells + seq_along(x$rows)
            wrote <- c(wrote, s)
            n_cells <- n_cells + length(x$rows)
            if (catalyst) {
                ff <- x$ff[, unlist(reads[[s]]$marker_cols[mk$antigen[shared]])]
                flowCore::colnames(ff) <- mk$fcs_colname[shared]
                write_filtered_fcs(
                    ff,
                    x$rows,
                    out_file(cdir, "fcs", paste0(stem[[s]], ".fcs")),
                    list(
                        CYRAVEN_STEP = FILTER_STEPS[["cd45"]],
                        CYRAVEN_PARENT_FILE = basename(reads[[s]]$path),
                        CYRAVEN_PARENT_EVENTS = nrow(x$ff),
                        CYRAVEN_VALUES = "compensated",
                        CYRAVEN_COMPENSATION = reads[[s]]$compensation %||%
                            "unknown",
                        CYRAVEN_VERSION = as.character(utils::packageVersion(
                            "cyRAVEN"
                        ))
                    )
                )
                rm(ff)
            }
            if (have_sce) {
                lin_all[, at] <- t(x$linear[, shared, drop = FALSE])
            }
            if (have_sce || cycondor) {
                trans_all[, at] <- t(x$transformed[, shared, drop = FALSE])
                cells[[s]] <- cbind(
                    sample_id = s,
                    x$cells,
                    stringsAsFactors = FALSE
                )
            }
            if (spectre) {
                nm <- ifelse(
                    mk$mixed,
                    mk$antigen,
                    paste(mk$fcs_colname, mk$antigen, sep = "_")
                )
                suffix <- switch(
                    tr$method %||% "none",
                    arcsinh = "_asinh",
                    logicle = "_logicle",
                    NULL
                )
                tab <- stats::setNames(as.data.frame(x$linear), nm)
                if (!is.null(suffix)) {
                    tab <- cbind(
                        tab,
                        stats::setNames(
                            as.data.frame(x$transformed),
                            paste0(nm, suffix)
                        )
                    )
                }
                m <- samples[samples$sample_id == s, , drop = FALSE]
                tab$Sample <- s
                tab$Group <- m$condition
                for (k in c("patient_id", "batch", "timepoint")) {
                    if (!is.null(m[[k]])) {
                        tab[[c(
                            patient_id = "Patient",
                            batch = "Batch",
                            timepoint = "Timepoint"
                        )[[k]]]] <- m[[k]]
                    }
                }
                tab$Population <- x$cells$population
                for (k in all_masks) {
                    tab[[paste0("pop_", k)]] <- if (k %in% colnames(x$masks)) {
                        x$masks[, k]
                    } else {
                        NA_integer_
                    }
                }
                tab$file_event <- x$cells$file_event
                tab$UMAP_X <- x$cells$umap_1
                tab$UMAP_Y <- x$cells$umap_2
                # One thread: with several, fwrite() of data.table 1.17.0 left
                # memory here that R never freed, 17 GB after 24 small tables.
                data.table::fwrite(
                    tab,
                    out_file(sdir, "data", paste0(stem[[s]], ".csv")),
                    nThread = 1L
                )
            }
        }
        if (!length(wrote)) {
            next
        }
        md <- samples[samples$sample_id %in% wrote, , drop = FALSE]
        # Samples that could not be exported left columns unused at the end.
        if (n_cells < n_max) {
            if (!is.null(lin_all)) {
                lin_all <- lin_all[, seq_len(n_cells), drop = FALSE]
            }
            if (!is.null(trans_all)) {
                trans_all <- trans_all[, seq_len(n_cells), drop = FALSE]
            }
        }
        cells <- do.call(rbind, cells)
        if (catalyst) {
            utils::write.csv(
                mk[
                    shared,
                    c("fcs_colname", "antigen", "marker_class", "cofactor")
                ],
                out_file(cdir, "panel.csv"),
                row.names = FALSE
            )
            utils::write.csv(
                cbind(file_name = paste0(stem[md$sample_id], ".fcs"), md),
                out_file(cdir, "md.csv"),
                row.names = FALSE
            )
            if (have_sce) {
                sce <- as_sce(lin_all, trans_all, cells, mk[shared, ], md)
                rm(lin_all)
                S4Vectors::metadata(sce)$cyraven <- list(
                    version = as.character(utils::packageVersion("cyRAVEN")),
                    transform = tr$method,
                    panel = p
                )
                saveRDS(sce, out_file(cdir, "cyraven_sce.rds"))
                rm(sce)
            }
            done[[length(done) + 1L]] <- data.frame(
                output = "catalyst",
                panel = p,
                folder = cdir,
                samples = length(wrote),
                cells = n_cells,
                markers = sum(shared),
                sce = have_sce
            )
        }
        if (cycondor) {
            dir.create(odir, recursive = TRUE, showWarnings = FALSE)
            f <- vapply(md$sample_id, function(s) basename(reads[[s]]$path), "")
            md$expfcs_filename <- if (anyDuplicated(f)) {
                md$sample_id
            } else {
                unname(f)
            }
            fcd <- as_fcd(trans_all, cells, md, tr$method)
            fcd$extras$cyraven <- list(
                panel = p,
                markers = mk[
                    shared,
                    c("fcs_colname", "antigen", "marker_class", "cofactor")
                ]
            )
            saveRDS(fcd, out_file(odir, "cyraven_fcd.rds"))
            rm(fcd)
            md$expfcs_filename <- NULL
            done[[length(done) + 1L]] <- data.frame(
                output = "cycondor",
                panel = p,
                folder = odir,
                samples = length(wrote),
                cells = n_cells,
                markers = sum(shared),
                sce = NA
            )
        }
        if (spectre) {
            tb <- cbind(FileName = unname(stem[md$sample_id]), md)
            names(tb) <- sub(
                "^sample_id$",
                "Sample",
                sub(
                    "^condition$",
                    "Group",
                    sub(
                        "^patient_id$",
                        "Patient",
                        sub(
                            "^batch$",
                            "Batch",
                            sub("^timepoint$", "Timepoint", names(tb))
                        )
                    )
                )
            )
            tb$Cells <- vapply(
                md$sample_id,
                function(s) sum(gates[[s]]$masks$cd45_pos),
                0
            )
            utils::write.csv(
                tb,
                out_file(sdir, "sample_table.csv"),
                row.names = FALSE
            )
            done[[length(done) + 1L]] <- data.frame(
                output = "spectre",
                panel = p,
                folder = sdir,
                samples = length(wrote),
                cells = n_cells,
                markers = nrow(mk),
                sce = NA
            )
        }
    }
    invisible(if (length(done)) do.call(rbind, done))
}
