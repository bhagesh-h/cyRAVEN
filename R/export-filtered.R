# The events left after each step, as FCS files
#
# A saved gate does not contain what was removed before gating (saturated
# events, unstable intervals, PeacoQC). These files hold the cells behind a
# number for use in another program.
#
# Every read carries `file_event`, the position of each kept event in the file.
# A step is a set of rows of the original file, which is read again and written
# without the other rows. The values are those of the instrument.
#
# "stored" keeps the values of the file together with its spillover matrix, so a
# program that compensates on opening does this once. "compensated" writes the
# linear compensated values and removes the matrix, for programs that do not
# compensate on import (CATALYST's prepData(), Spectre's read.files()).
# Transformed values are not written, because the reading program would
# transform them again.

#' The steps `--export-filtered-fcs` can write, in the order they are applied
#' @return a named character vector: the folder of each step.
#' @keywords internal
FILTER_STEPS <- c(
    margins = "01_margins",
    acquisition = "02_acquisition_qc",
    leukocytes = "03_leukocytes",
    singlets = "04_singlets",
    live = "05_live",
    cd45 = "06_cd45"
)

#' The keywords an FCS file may keep its spillover matrix under
#' @return a character vector.
#' @keywords internal
SPILL_KEYWORDS <- c("$SPILLOVER", "SPILL", "$SPILL", "spillover")

#' Read the value of `--export-filtered-fcs`
#'
#' @param x comma-separated step names, "populations", "all" or "none"
#' @return list(steps, populations), or NULL when `x` is empty or "none"
#' @keywords internal
parse_filter_steps <- function(x) {
    if (is.null(x)) {
        return(NULL)
    }
    v <- tolower(trimws(strsplit(as.character(x), ",", fixed = TRUE)[[1]]))
    v <- v[nzchar(v)]
    if (!length(v) || identical(v, "none")) {
        return(NULL)
    }
    known <- c(names(FILTER_STEPS), "populations", "all")
    bad <- setdiff(v, known)
    if (length(bad)) {
        stop(
            "--export-filtered-fcs: unknown step(s) ",
            paste(bad, collapse = ", "),
            ". Use any of ",
            paste(known, collapse = ", "),
            ", or none alone",
            call. = FALSE
        )
    }
    if ("all" %in% v) {
        return(list(steps = names(FILTER_STEPS), populations = TRUE))
    }
    list(
        steps = intersect(names(FILTER_STEPS), v),
        populations = "populations" %in% v
    )
}

#' The original-file rows left after each step of one sample
#'
#' @param rd the sample's read, with `file_event` and `file_event_margins`
#' @param gate its gate object from [apply_gate_hierarchy()]
#' @param scored its scoring result, with a mask per population
#' @param acquisition whether unstable or PeacoQC-flagged events were removed
#' @return list(steps, populations), each a named list of integer rows of the
#'   original file in file order
#' @keywords internal
filtered_event_sets <- function(rd, gate, scored = NULL, acquisition = FALSE) {
    fe <- rd$file_event
    m <- gate$masks
    if (is.null(fe) || is.null(m) || length(fe) != length(m$cd45_pos)) {
        stop("event positions and gate masks do not match", call. = FALSE)
    }
    within <- m$leukocytes & m$single_cells
    steps <- list(
        margins = rd$file_event_margins %||% fe,
        acquisition = if (acquisition) fe,
        leukocytes = fe[m$leukocytes],
        singlets = fe[within],
        live = fe[within & m$live_cells],
        cd45 = fe[within & m$live_cells & m$cd45_pos]
    )
    pops <- lapply(scored$masks, function(p) fe[which(p & m$cd45_pos)])
    list(steps = steps[!vapply(steps, is.null, logical(1))], populations = pops)
}

#' One sample's file as a flowFrame ready to be subset and written
#'
#' Integer channels stored on a log scale (`$PnE`) are written linear: the
#' subset is written as floating point, for which FCS 3.1 allows no log
#' amplification.
#'
#' @param path the original FCS file
#' @param values "stored" or "compensated"
#' @param external matrix from `--spillover`, or NULL
#' @param cap whether the run capped saturated events instead of removing them;
#'   a compensated export then starts from the capped values, as the run did
#' @param used channels the cap applies to, in `alter.names` spelling
#' @param platform `"fluorescence"` or `"mass"`, as the file was read.
#' @return list(ff, linearised, compensation): the frame, the number of channels
#'   converted and the compensation status of its values
#' @keywords internal
filtered_source_frame <- function(
    path,
    values = "stored",
    external = NULL,
    cap = FALSE,
    used = NULL,
    platform = "fluorescence"
) {
    ff <- flowCore::read.FCS(
        path,
        transformation = FALSE,
        truncate_max_range = FALSE
    )
    kw <- flowCore::keyword(ff)
    ex <- flowCore::exprs(ff)
    nm <- colnames(ex)
    colnames(ex) <- make.names(nm)
    lin <- suppressMessages(linearise_channels(ex, kw))
    ex <- lin$exprs
    conv <- which(lin$scale$stored == "log, linearised")
    comp <- "none applied to the stored values"
    if (identical(values, "compensated")) {
        if (cap) {
            ex <- suppressMessages(clamp_to_declared_range(ex, lin$scale, used))
        }
        # The matrix names the channels as the file does ("FITC-A"). The run
        # reads both with make.names(), and so does this function.
        ckw <- kw
        for (k in intersect(SPILL_KEYWORDS, names(ckw))) {
            if (is.matrix(ckw[[k]])) {
                colnames(ckw[[k]]) <- make.names(colnames(ckw[[k]]))
            }
        }
        ex <- suppressMessages(maybe_compensate(
            ex,
            ckw,
            external = external,
            platform = platform
        ))
        comp <- attr(ex, "compensation")
        attr(ex, "compensation") <- attr(ex, "spillover") <- NULL
    }
    ex <- matrix(as.numeric(ex), nrow(ex), dimnames = list(NULL, nm))
    pars <- flowCore::parameters(ff)
    pd <- flowCore::pData(pars)
    for (i in conv) {
        pd$range[i] <- lin$scale$range[i]
        pd$minRange[i] <- 0
        pd$maxRange[i] <- lin$scale$range[i]
        kw[[paste0("$P", i, "E")]] <- "0,0"
        kw[[paste0("$P", i, "R")]] <- format(
            lin$scale$range[i],
            scientific = FALSE
        )
    }
    flowCore::pData(pars) <- pd
    if (identical(values, "compensated")) {
        kw[c(SPILL_KEYWORDS, "$COMP")] <- NULL
    }
    # The file is no longer the instrument's original, and this optional keyword
    # may say it is.
    kw[["$ORIGINALITY"]] <- NULL
    kw[grepl("^(flowCore_|transformation$)", names(kw))] <- NULL
    list(
        ff = methods::new(
            "flowFrame",
            exprs = ex,
            parameters = pars,
            description = kw
        ),
        linearised = length(conv),
        compensation = comp
    )
}

#' Integers as text, never in scientific notation
#' @return a character vector.
#' @keywords internal
format_int <- function(x) sprintf("%d", as.integer(x))

#' Write one subset of a file
#'
#' @param ff flowFrame from [filtered_source_frame()]
#' @param rows rows of the original file to keep
#' @param path destination
#' @param keywords named list of keywords to add
#' @return `path`, invisibly
#' @keywords internal
write_filtered_fcs <- function(ff, rows, path, keywords = list()) {
    sub <- ff[rows, ]
    # $FIL and GUID name the data set. Left as they were, every step of one
    # sample would claim to be the same data set as the original.
    add <- c(
        list(
            `$FIL` = basename(path),
            GUID = basename(path),
            FILENAME = basename(path)
        ),
        keywords
    )
    for (k in names(add)) {
        flowCore::keyword(sub)[[k]] <- as.character(add[[k]])
    }
    suppressWarnings(flowCore::write.FCS(sub, path))
    invisible(path)
}

#' Write the events left after each step as FCS files
#'
#' One folder per step under `outdir`, each with one file per sample under the
#' same name, so any folder can be opened as a data set on its own:
#' `01_margins`, `02_acquisition_qc` (only when events were removed for
#' acquisition stability), `03_leukocytes`, `04_singlets`, `05_live`,
#' `06_cd45`, and `pop_<population>`.
#'
#' Beside them, `filtered_fcs_index.csv` has one row per sample and step, also
#' for the steps not written, and `event_filter.csv.gz` one row per event read:
#' its position in the original file and the first step that removed it (`kept`
#' for CD45+ events).
#'
#' Files that an earlier index in `outdir` lists are removed first, so that a
#' folder never mixes the samples of two runs.
#'
#' A step with no events is recorded in the index and not written: an FCS file
#' without events cannot be read back by flowCore.
#'
#' @param reads per-sample reads
#' @param gates per-sample gate objects
#' @param pops per-sample scoring results
#' @param paths named character vector, sample id to the original file
#' @param outdir destination directory
#' @param steps result of [parse_filter_steps()]
#' @param values "stored" or "compensated"; see the file header
#' @param external matrix from `--spillover`, or NULL
#' @param acquisition whether unstable or PeacoQC-flagged events were removed
#' @param cap whether saturated events were capped (`--keep-margin-events`)
#' @return the index, invisibly
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 2)
#' paths <- setNames(
#'     file.path(x$files$fcs, x$samples$file),
#'     x$samples$sample_id
#' )
#' out <- tempfile("filtered")
#' index <- export_filtered_fcs(x$reads, x$gates, x$pops, paths, out)
#' index
#' list.files(out, recursive = TRUE)
#' @export
export_filtered_fcs <- function(
    reads,
    gates,
    pops,
    paths,
    outdir,
    steps = parse_filter_steps("cd45"),
    values = c("stored", "compensated"),
    external = NULL,
    acquisition = FALSE,
    cap = FALSE
) {
    values <- match.arg(values)
    if (is.null(getOption("cyraven.output_root"))) {
        dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    }
    old <- out_file(outdir, "filtered_fcs_index.csv")
    if (file.exists(old)) {
        f <- tryCatch(
            utils::read.csv(old, stringsAsFactors = FALSE)$file,
            error = function(e) NULL
        )
        f <- f[
            !is.na(f) &
                grepl("^[A-Za-z0-9._-]+/[A-Za-z0-9._-]+[.]fcs$", f) &
                !startsWith(f, "..")
        ]
        unlink(out_file(outdir, f))
        for (d in out_dir(outdir, unique(dirname(f)), format = "fcs")) {
            if (
                dir.exists(d) &&
                    !length(list.files(d, all.files = TRUE, no.. = TRUE))
            ) {
                unlink(d, recursive = TRUE)
            }
        }
    }
    safe <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)
    ids <- intersect(names(pops), names(gates))
    fname <- stats::setNames(
        paste0(make.unique(safe(ids), sep = "_"), ".fcs"),
        ids
    )
    all_pops <- unique(unlist(lapply(pops[ids], function(P) {
        names(P$scored$masks)
    })))
    pdir <- stats::setNames(
        make.unique(paste0("pop_", safe(all_pops)), sep = "_"),
        all_pops
    )
    # One connection for all samples: fwrite(append = TRUE) to a gzip file
    # leaves everything after the first sample unreadable (data.table 1.17.0).
    ef <- gzfile(out_file(outdir, "event_filter.csv.gz"), open = "wt")
    on.exit(close(ef), add = TRUE)
    writeLines("sample_id,file_event,removed_at", ef)
    index <- list()
    for (s in ids) {
        # After a large earlier step R waits long before it collects, and the
        # whole files read here would pile up, about 1 GB per sample.
        src <- NULL
        gc()
        rd <- reads[[s]]
        sets <- filtered_event_sets(
            rd,
            gates[[s]],
            pops[[s]]$scored,
            acquisition
        )
        n_read <- if (is.null(rd$file_event_read)) {
            rd$n_events_read
        } else {
            length(rd$file_event_read)
        }
        path <- paths[[s]]
        src <- if (!is.na(path) && file.exists(path)) {
            filtered_source_frame(
                path,
                values,
                external,
                cap,
                unique(c(
                    unname(rd$marker_cols),
                    unname(unlist(rd$scatter_cols))
                )),
                platform = rd$platform %||% "fluorescence"
            )
        }
        if (is.null(src)) {
            log_msg(
                "  WARNING ",
                s,
                ": original file not found, its filtered files are not written"
            )
        }

        if (
            !is.null(src) &&
                values == "compensated" &&
                !identical(src$compensation, rd$compensation)
        ) {
            stop(
                s,
                ": the export would hold values the run did not use (",
                src$compensation,
                "; the run: ",
                rd$compensation,
                ")",
                call. = FALSE
            )
        }

        # ---- which step removed each event ----
        read_at <- rd$file_event_read %||% seq_len(n_read)
        first <- rep("kept", length(read_at))
        left <- rep(TRUE, length(read_at))
        for (st in names(sets$steps)) {
            now <- read_at %in% sets$steps[[st]]
            first[left & !now] <- FILTER_STEPS[[st]]
            left <- left & now
        }
        writeLines(
            paste0(
                '"',
                gsub('"', '""', s, fixed = TRUE),
                '",',
                format_int(read_at),
                ",",
                first
            ),
            ef
        )

        # ---- the files ----
        before <- n_read
        items <- c(
            lapply(names(sets$steps), function(st) {
                list(
                    dir = FILTER_STEPS[[st]],
                    rows = sets$steps[[st]],
                    chain = TRUE,
                    write = st %in% steps$steps
                )
            }),
            lapply(names(sets$populations), function(p) {
                list(
                    dir = pdir[[p]],
                    rows = sets$populations[[p]],
                    chain = FALSE,
                    write = isTRUE(steps$populations),
                    pop = p
                )
            })
        )
        for (it in items) {
            n <- length(it$rows)
            rel <- file.path(it$dir, fname[[s]])
            note <- if (!it$write) {
                "not requested"
            } else if (is.null(src)) {
                "original file not found"
            } else if (!n) {
                "no events: not written"
            } else {
                ""
            }
            if (!nzchar(note)) {
                dir.create(
                    out_dir(outdir, it$dir, format = "fcs"),
                    recursive = TRUE,
                    showWarnings = FALSE
                )
                write_filtered_fcs(
                    src$ff,
                    it$rows,
                    out_file(outdir, rel),
                    list(
                        CYRAVEN_STEP = it$dir,
                        CYRAVEN_PARENT_FILE = basename(path),
                        CYRAVEN_PARENT_EVENTS = nrow(src$ff),
                        CYRAVEN_VALUES = values,
                        CYRAVEN_COMPENSATION = src$compensation,
                        CYRAVEN_VERSION = as.character(utils::packageVersion(
                            "cyRAVEN"
                        ))
                    )
                )
            }
            index[[length(index) + 1L]] <- data.frame(
                sample_id = s,
                step = it$dir,
                population = it$pop %||% NA_character_,
                file = if (nzchar(note)) NA_character_ else rel,
                parent_file = basename(as.character(path)),
                events_before = if (it$chain) {
                    before
                } else {
                    length(sets$steps$cd45)
                },
                events = n,
                pct_of_before = round(
                    100 *
                        n /
                        max(
                            1L,
                            if (it$chain) before else length(sets$steps$cd45)
                        ),
                    3
                ),
                values = values,
                note = note,
                stringsAsFactors = FALSE
            )
            if (it$chain) before <- n
        }
        if (!is.null(src) && src$linearised) {
            log_msg(
                "  ",
                s,
                ": ",
                src$linearised,
                " log-amplified channel(s) written linear"
            )
        }
    }
    if (!length(index)) {
        return(invisible(NULL))
    }
    index <- do.call(rbind, index)
    utils::write.csv(
        index,
        out_file(outdir, "filtered_fcs_index.csv"),
        row.names = FALSE
    )
    invisible(index)
}

#' Megabytes the requested filtered files will take
#'
#' Four bytes per event and channel, the size FCS floating-point data have.
#' @inheritParams export_filtered_fcs
#' @return number of megabytes
#' @keywords internal
filtered_fcs_size <- function(reads, gates, pops, steps, acquisition = FALSE) {
    sum(vapply(
        intersect(names(pops), names(gates)),
        function(s) {
            x <- filtered_event_sets(
                reads[[s]],
                gates[[s]],
                pops[[s]]$scored,
                acquisition
            )
            n <- sum(lengths(x$steps[intersect(names(x$steps), steps$steps)])) +
                if (isTRUE(steps$populations)) {
                    sum(lengths(x$populations))
                } else {
                    0
                }
            4 * n * length(reads[[s]]$channel_names)
        },
        numeric(1)
    )) /
        1e6
}
