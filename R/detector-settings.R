# =============================================================================
# Detector settings across files
# =============================================================================
#
# Peer-median cuts, control-anchored cuts, threshold drift and baseline
# conformance all assume every file was acquired at the same detector settings.
# A voltage changed between samples, or between a sample and its control, moves
# a cut for an optical reason. FCS 3.x
# records the voltage as $PnV (some instruments, Cytek Mosaic among them, write
# a gain as $PnG instead); the instrument is $CYT and its serial $CYTSN. Where a
# file carries neither voltage nor gain, that is reported as unknown, never as
# consistent.

#' Detector settings of every file, per channel the analysis uses
#'
#' @param reads named list of [read_fcs_resolved()] results.
#' @param controls sample ids of declared control tubes.
#' @return list(table, notes): `table` one row per sample and channel with
#'   `voltage`, `gain`, `cytometer`, `serial`, `is_control`; `notes` the
#'   messages to log.
#' @keywords internal
detector_settings <- function(reads, controls = character(0)) {
    kwv <- function(kw, k) {
        v <- kw[[k]] %||% NA_character_
        v <- suppressWarnings(as.character(v)[1])
        if (is.null(v) || !nzchar(trimws(v %||% ""))) {
            NA_character_
        } else {
            trimws(v)
        }
    }
    rows <- lapply(names(reads), function(s) {
        rd <- reads[[s]]
        kw <- rd$keywords %||% list()
        used <- c(rd$marker_cols, rd$scatter_cols)
        if (!length(used)) {
            return(NULL)
        }
        data.frame(
            sample_id = s,
            channel = rd$channel_names[unname(used)],
            marker = names(used),
            voltage = vapply(
                unname(used),
                function(i) kwv(kw, paste0("$P", i, "V")),
                ""
            ),
            gain = vapply(
                unname(used),
                function(i) kwv(kw, paste0("$P", i, "G")),
                ""
            ),
            cytometer = kwv(kw, "$CYT"),
            serial = kwv(kw, "$CYTSN"),
            is_control = s %in% controls,
            stringsAsFactors = FALSE
        )
    })
    tab <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
    notes <- character(0)
    if (is.null(tab) || !nrow(tab)) {
        return(list(table = tab, notes = notes))
    }
    tab$setting <- ifelse(
        !is.na(tab$voltage),
        paste0("V ", tab$voltage),
        ifelse(!is.na(tab$gain), paste0("gain ", tab$gain), NA_character_)
    )
    smp <- tab[!tab$is_control & !is.na(tab$setting), , drop = FALSE]
    if (all(is.na(tab$setting))) {
        notes <- c(
            notes,
            paste0(
                "detector settings: no file carries $PnV or $PnG, so voltages ",
                "could not be compared between files (unknown, not consistent)"
            )
        )
    } else {
        for (mk in unique(smp$marker)) {
            v <- unique(smp$setting[smp$marker == mk])
            if (length(v) > 1L) {
                notes <- c(
                    notes,
                    paste0(
                        "WARNING detector settings differ between samples for ",
                        mk,
                        ": ",
                        paste(utils::head(v, 4), collapse = ", ")
                    )
                )
            }
        }
        for (cs in intersect(controls, unique(tab$sample_id))) {
            ct <- tab[tab$sample_id == cs, , drop = FALSE]
            ref <- tapply(smp$setting, smp$marker, function(x) {
                names(sort(table(x), decreasing = TRUE))[1]
            })
            bad <- ct$marker[
                !is.na(ct$setting) &
                    !is.na(ref[ct$marker]) &
                    ct$setting != ref[ct$marker]
            ]
            if (length(bad)) {
                notes <- c(
                    notes,
                    paste0(
                        "WARNING control ",
                        cs,
                        " was acquired at other settings than the samples for ",
                        paste(utils::head(bad, 6), collapse = ", "),
                        "; a cut it anchors moves for an optical reason"
                    )
                )
            }
        }
    }
    inst <- unique(stats::na.omit(paste(tab$cytometer, tab$serial)))
    if (length(inst) > 1L) {
        notes <- c(
            notes,
            paste0(
                "WARNING files come from ",
                length(inst),
                " instruments: ",
                paste(utils::head(inst, 4), collapse = "; ")
            )
        )
    }
    list(table = tab, notes = notes)
}
