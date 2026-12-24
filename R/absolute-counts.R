# External absolute cell counts (--absolute-counts)
#
# wbc_per_ul turns this pipeline's own pct_of_cd45_pos into a concentration with
# one blood count per sample. A count measured per population (dual-platform
# counting, counting beads, a clinical laboratory) is independent of the gates
# here, so it is read and reported as its own dataset and not merged into
# `freq`.
#
# Expected layout (wide, as exported from Excel or FlowJo):
# * first row: population names, one per column, starting after column 1. A
#   column with a header and no numbers, such as "in 1 mL blood", is a unit
#   label and is skipped.
# * first column: sample identifier, one row per sample.
# * blank rows are ignored.
#
# The identifier is matched to the patient_id or to the file name of the
# --sample-map, because exports often mix the two.

#' Normalize any --absolute-counts input to one CSV file
#'
#' Spreadsheets with counts have an irregular layout (blank rows, a column with
#' units). Every input format is therefore converted to one CSV first, and only
#' that CSV is parsed. It is written to `outdir`, so it can be opened when a
#' match or a number looks wrong.
#' @param path File path.
#' @param outdir Directory to write outputs to.
#' @return the path of the CSV file written.
#' @keywords internal
absolute_counts_to_csv <- function(path, outdir) {
    ext <- tolower(tools::file_ext(path))
    grid <- switch(
        ext,
        xlsx = {
            if (!requireNamespace("readxl", quietly = TRUE)) {
                stop(
                    "--absolute-counts points at an .xlsx file, which needs ",
                    "the 'readxl' ",
                    "package.\n  run:  install.packages(\"readxl\")",
                    call. = FALSE
                )
            }
            # col_types = "text" everywhere: with col_names = FALSE the header
            # row (text) sits in the same column as the data rows (numeric), and
            # letting readxl guess a column type per column risks it guessing
            # "numeric" and turning the header cell into NA.
            as.data.frame(
                readxl::read_excel(
                    path,
                    col_names = FALSE,
                    col_types = "text",
                    .name_repair = "minimal"
                ),
                stringsAsFactors = FALSE
            )
        },
        tsv = ,
        txt = utils::read.delim(
            path,
            header = FALSE,
            colClasses = "character",
            check.names = FALSE,
            blank.lines.skip = FALSE,
            fill = TRUE,
            quote = "",
            stringsAsFactors = FALSE
        ),
        NULL
    )
    if (is.null(grid) && ext != "csv") {
        stop(
            "--absolute-counts: unrecognized extension '.",
            ext,
            "' (expected .xlsx, .csv, or .tsv)",
            call. = FALSE
        )
    }
    csv_path <- out_file(outdir, "absolute_counts_raw.csv")
    if (is.null(grid)) {
        file.copy(path, csv_path, overwrite = TRUE)
    } else {
        grid[] <- lapply(grid, function(col) {
            ifelse(is.na(col), "", trimws(as.character(col)))
        })
        utils::write.table(
            grid,
            csv_path,
            sep = ",",
            row.names = FALSE,
            col.names = FALSE,
            na = "",
            qmethod = "double",
            fileEncoding = "UTF-8"
        )
    }
    log_msg(
        "  --absolute-counts: normalized ",
        basename(path),
        " -> ",
        csv_path
    )
    csv_path
}

#' Parse the normalized CSV into long format: sample_raw, population,
#' cells_per_ul
#'
#' A column holds counts when it has header text and at least one number below
#' it. A column with header text and no numbers (for example "in 1 mL blood") is
#' read as the unit, and counts per mL are converted to cells per microlitre.
#' Without a unit the values are taken as cells per microlitre, with a message
#' in the log.
#' @param csv_path The csv path.
#' @return a data.frame with `sample_raw`, `population` and `cells_per_ul`.
#' @keywords internal
parse_absolute_counts_csv <- function(csv_path) {
    grid <- as.matrix(read.csv(
        csv_path,
        header = FALSE,
        colClasses = "character",
        check.names = FALSE,
        na.strings = character(0),
        blank.lines.skip = FALSE,
        fill = TRUE
    ))
    if (nrow(grid) < 2L) {
        stop(
            "--absolute-counts: no data rows found below the header row",
            call. = FALSE
        )
    }

    header <- trimws(grid[1, ])
    body <- grid[-1, , drop = FALSE]
    is_num <- function(x) {
        suppressWarnings(!is.na(as.numeric(x)) & nzchar(trimws(x)))
    }

    has_data <- vapply(
        seq_len(ncol(body)),
        function(j) any(is_num(body[, j])),
        logical(1)
    )
    pop_cols <- which(has_data & nzchar(header))
    if (!length(pop_cols)) {
        stop(
            "--absolute-counts: no column has both a header label and a ",
            "numeric value",
            call. = FALSE
        )
    }

    spacer <- header[nzchar(header)]
    spacer <- spacer[!seq_along(header)[nzchar(header)] %in% pop_cols]
    spacer_txt <- paste(spacer, collapse = " ")
    scale_to_ul <- if (
        grepl("(?i)micro.?lit|\\bu[l]\\b|\u00b5\\s*l", spacer_txt, perl = TRUE)
    ) {
        1
    } else if (grepl("(?i)\\bm[l]\\b|milli.?lit", spacer_txt, perl = TRUE)) {
        1 / 1000
    } else {
        NA_real_
    }
    if (is.na(scale_to_ul)) {
        log_msg(
            "  NOTE --absolute-counts: no mL/\u00b5L unit label found (looked ",
            "at: '",
            spacer_txt,
            "'); assuming values are already cells/\u00b5L. VERIFY this",
            " before trusting absolute_counts.png/csv."
        )
        scale_to_ul <- 1
    } else if (scale_to_ul != 1) {
        log_msg(
            "  --absolute-counts: header label '",
            trimws(spacer_txt),
            "' -> treating values as cells/mL, converting to cells/\u00b5L ",
            "(\u00f7 1000)"
        )
    }

    rows <- lapply(seq_len(nrow(body)), function(i) {
        # unname(): a single-cell matrix extraction still carries a name from
        # the column dimnames (R quirk), which data.frame() below would
        # otherwise warn about and discard anyway ("row names were found from a
        # short variable")
        sample_raw <- unname(trimws(body[i, 1]))
        if (!nzchar(sample_raw)) {
            return(NULL)
        } # blank cohort-separator row
        vals <- suppressWarnings(as.numeric(body[i, pop_cols]))
        keep <- !is.na(vals)
        if (!any(keep)) {
            return(NULL)
        }
        data.frame(
            sample_raw = sample_raw,
            population = unname(header[pop_cols][keep]),
            cells_per_ul = unname(vals[keep]) * scale_to_ul,
            stringsAsFactors = FALSE
        )
    })
    out <- do.call(rbind, rows)
    if (is.null(out) || !nrow(out)) {
        stop(
            "--absolute-counts: every data row was blank or non-numeric",
            call. = FALSE
        )
    }
    out
}

#' Resolve sample_id -> an arbitrary patient-table column, via the sample map
#'
#' Shared by the between-group figures (grouping column, e.g. "cohort") and by
#' --absolute-counts sample matching (see below): both need patient_id as the
#' join key between the patient table and the sample map's per-file rows.
#' @param patients Patient metadata table, keyed by patient_id.
#' @param smap Sample map joining sample_id to patient_id.
#' @param gcol The gcol.
#' @return a character vector of group labels named by sample, or `NULL` when
#'   no sample has one.
#' @keywords internal
resolve_group_of <- function(patients, smap, gcol) {
    if (
        is.null(patients) ||
            !gcol %in% names(patients) ||
            is.null(smap) ||
            !"patient_id" %in% names(smap)
    ) {
        return(NULL)
    }
    k <- smap[,
        intersect(c("sample_id", "well", "patient_id"), names(smap)),
        drop = FALSE
    ]
    k$sample_id <- k$sample_id %||% k$well
    pg <- patients[, c("patient_id", gcol)]
    pg <- pg[
        !is.na(pg[[gcol]]) & nzchar(as.character(pg[[gcol]])),
        ,
        drop = FALSE
    ]
    if (!nrow(pg)) {
        return(NULL)
    }
    k$.j <- norm_id(k$patient_id)
    pg$.j <- norm_id(pg$patient_id)
    m <- merge(k, pg[, c(".j", gcol)], by = ".j", all.x = TRUE)
    m <- m[!is.na(m[[gcol]]) & !is.na(m$sample_id), , drop = FALSE]
    if (!nrow(m)) {
        return(NULL)
    }
    setNames(as.character(m[[gcol]]), m$sample_id)
}

#' Study group per sample, from the patient table or else the sample map
#' @param patients Patient table, or NULL.
#' @param smap Sample map.
#' @param gcol Group column; NULL means `cohort`, as in the statistics.
#' @return named character vector sample_id -> group without blanks, or NULL.
#' @keywords internal
sample_groups <- function(patients, smap, gcol = NULL) {
    gcol <- gcol %||% "cohort"
    if (
        !is.null(patients) &&
            gcol %in% names(patients) &&
            "patient_id" %in% names(smap)
    ) {
        return(resolve_group_of(patients, smap, gcol))
    }
    if (is.null(smap) || !all(c("sample_id", gcol) %in% names(smap))) {
        return(NULL)
    }
    g <- as.character(smap[[gcol]])
    k <- !is.na(g) & nzchar(g) & !is.na(smap$sample_id)
    if (any(k)) stats::setNames(g[k], smap$sample_id[k]) else NULL
}

#' Match each --absolute-counts row to this run's sample_id
#'
#' Tries the patient_id first, then the file name. Case, spaces, the extension
#' and a trailing " copy" are ignored. Rows that match neither are dropped and
#' named in the log.
#' @param ac The ac.
#' @param smap Sample map joining sample_id to patient_id.
#' @return `ac` with its `sample_id` column filled in, without the rows that
#'   matched no sample.
#' @keywords internal
match_absolute_counts_samples <- function(ac, smap) {
    strip <- function(x) {
        norm_id(sub("\\s+copy$", "", sub("[.](fcs|FCS)$", "", trimws(x))))
    }
    key <- strip(ac$sample_raw)

    # A patient key names a sample only where the patient has one: with several
    # acquisitions (timepoints) the lookup returned the first of them, so a
    # count was attached to whichever visit came first in the sheet. Such keys
    # go on to the file-name match and, failing that, are reported unmatched,
    # as --total-counts reports an ambiguous patient.
    by_patient <- if ("patient_id" %in% names(smap)) {
        pk <- strip(smap$patient_id)
        one <- !pk %in% pk[duplicated(pk)]
        setNames(smap$sample_id[one], pk[one])
    } else {
        NULL
    }

    # File match is a SUFFIX match, not exact: real acquisition filenames carry
    # a batch/folder prefix the counts sheet's row label never repeats (e.g.
    # "Blood samples_HC-13;2.fcs" vs a row labelled "HC-13;2.fcs"). A delimiter
    # (_, space or -) must sit immediately before the matched suffix, so "HC-1"
    # cannot accidentally match a file ending in "...HC-11"; an ambiguous key
    # matching more than one file is treated as no match rather than guessed.
    file_stripped <- strip(basename(smap$file))
    find_file_match <- function(k) {
        hit <- which(file_stripped == k)
        if (!length(hit)) {
            ends <- endsWith(file_stripped, k)
            if (any(ends)) {
                cand <- which(ends)
                ok <- vapply(
                    cand,
                    function(i) {
                        h <- file_stripped[i]
                        if (nchar(h) == nchar(k)) {
                            return(TRUE)
                        }
                        substr(h, nchar(h) - nchar(k), nchar(h) - nchar(k)) %in%
                            c("_", " ", "-")
                    },
                    logical(1)
                )
                hit <- cand[ok]
            }
        }
        if (length(hit) == 1L) smap$sample_id[hit] else NA_character_
    }

    ac$sample_id <- if (!is.null(by_patient)) {
        unname(by_patient[key])
    } else {
        NA_character_
    }
    miss <- is.na(ac$sample_id)
    if (any(miss)) {
        ac$sample_id[miss] <- vapply(key[miss], find_file_match, character(1))
    }

    unmatched <- unique(ac$sample_raw[is.na(ac$sample_id)])
    if (length(unmatched)) {
        log_msg(
            "  NOTE --absolute-counts: ",
            length(unmatched),
            " label(s) matched no sample",
            " in --sample-map (check for typos) and are dropped: ",
            paste(unmatched, collapse = "; ")
        )
    }
    ac[!is.na(ac$sample_id), , drop = FALSE]
}

#' Load, normalize, parse and sample-match an --absolute-counts input
#' @param path File path.
#' @param smap Sample map joining sample_id to patient_id.
#' @param outdir Directory to write outputs to.
#' @return data.frame(sample_id, sample_raw, population, cells_per_ul) or NULL
#' @examples
#' file <- tempfile(fileext = ".csv")
#' writeLines(
#'     c("in 1 uL blood,CD4 T cells,B cells", "D01,812,240", "D02,455,198"),
#'     file
#' )
#' smap <- data.frame(
#'     file = c("S01.fcs", "S02.fcs"),
#'     sample_id = c("S01", "S02"),
#'     patient_id = c("D01", "D02")
#' )
#' out <- tempfile("counts")
#' dir.create(out)
#' load_absolute_counts(file, smap, out)
#' @export
load_absolute_counts <- function(path, smap, outdir) {
    if (is.null(smap)) {
        log_msg(
            "NOTE --absolute-counts requires --sample-map (for the sample_id ",
            "join); skipped"
        )
        return(NULL)
    }
    csv_path <- absolute_counts_to_csv(path, outdir)
    ac <- parse_absolute_counts_csv(csv_path)
    ac <- match_absolute_counts_samples(ac, smap)
    if (!nrow(ac)) {
        log_msg("NOTE --absolute-counts: no rows matched any sample; skipped")
        return(NULL)
    }
    log_msg(
        "  --absolute-counts: ",
        length(unique(ac$sample_id)),
        " sample(s), ",
        length(unique(ac$population)),
        " population(s) matched"
    )
    ac
}

# =============================================================================

#' Each sample's specimen type, where the sheet records one
#'
#' Read from a `sample_type`, `specimen`, `material` or `sample_material`
#' column of the sample map, or of the patient table through `patient_id`.
#'
#' @param smap sample map, or NULL.
#' @param patients patient table, or NULL.
#' @return named character vector, sample id -> type, or NULL when no such
#'   column exists.
#' @keywords internal
sample_types <- function(smap, patients = NULL) {
    cols <- c("sample_type", "specimen", "material", "sample_material")
    if (is.null(smap) || !"sample_id" %in% names(smap)) {
        return(NULL)
    }
    hit <- intersect(cols, tolower(names(smap)))
    if (length(hit)) {
        v <- smap[[names(smap)[tolower(names(smap)) == hit[1]][1]]]
        return(stats::setNames(as.character(v), as.character(smap$sample_id)))
    }
    if (
        is.null(patients) ||
            !"patient_id" %in% names(smap) ||
            !"patient_id" %in% names(patients)
    ) {
        return(NULL)
    }
    hit <- intersect(cols, tolower(names(patients)))
    if (!length(hit)) {
        return(NULL)
    }
    v <- patients[[names(patients)[tolower(names(patients)) == hit[1]][1]]]
    m <- match(norm_id(smap$patient_id), norm_id(patients$patient_id))
    stats::setNames(as.character(v[m]), as.character(smap$sample_id))
}

#' Sample types that are not whole blood
#'
#' Peripheral blood mononuclear cells and other density-separated, enriched or
#' sorted preparations: their composition is not the blood's.
#' @return a regular expression.
#' @keywords internal
non_whole_blood_pattern <- function() {
    "pbmc|mononuclear|ficoll|density|isolated|enriched|sorted|purified|cultured"
}


#' The relative measurement error of each sample's WBC count
#'
#' Read from a `wbc_cv` column of the patient table, joined to samples on
#' patient as `wbc_per_ul` is. Values of 1 or more are read as percentages.
#'
#' @param patients the patient table, or NULL.
#' @param smap the sample map, or NULL.
#' @return named numeric (sample id -> relative CV), possibly empty.
#' @keywords internal
sample_wbc_cv <- function(patients, smap) {
    if (
        is.null(patients) ||
            !"wbc_cv" %in% names(patients) ||
            is.null(smap) ||
            !"patient_id" %in% names(smap)
    ) {
        return(stats::setNames(numeric(0), character(0)))
    }
    sid <- smap$sample_id %||% smap$well
    cv <- suppressWarnings(as.numeric(as.character(patients$wbc_cv)))
    cv <- ifelse(is.finite(cv) & cv >= 1, cv / 100, cv)
    m <- match(norm_id(smap$patient_id), norm_id(patients$patient_id))
    out <- stats::setNames(cv[m], sid)
    out[is.finite(out) & out >= 0]
}
