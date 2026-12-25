# The sample sheet
#
# One row per file with everything known about it: the sample, the patient, the
# group and batch, and external cell counts. It replaces three tables with
# different keys (sample map, patient table, absolute counts), whose joins can
# lose a patient or a count without an error.
#
# The population specification, thresholds, colours and translations stay in the
# YAML, because they describe the analysis and are the same for every sample.
#
# The reader divides the sheet into the three structures of the other route with
# the same functions, and a test compares every output of a study run both ways.
#
# A patient with several files repeats the patient attributes in every row. If
# two rows of a patient disagree, read_samplesheet() reports every difference
# and stops.

#' Reserved column names of the unified sample sheet
#'
#' `acquisition` names the file and how it was acquired; `subject` names
#' properties of the patient, which repeat across that patient's rows. Any
#' column not listed here and not carrying the count prefix is kept as a
#' study variable, usable as `--group-column`, `--batch-column` or a covariate.
#'
#' @return list(acquisition, subject, required, count_prefix)
#' @examples
#' samplesheet_columns()$acquisition
#' @export
samplesheet_columns <- function() {
    list(
        required = "file",
        # blood_volume_ml is per ACQUISITION rather than per subject: the same
        # patient's d0 and d7 draws are different volumes, and declaring it a
        # subject attribute would make that difference a conflict and stop the
        # run. add_total_counts() divides cells_absolute by it to get cells_per_ml.
        acquisition = c(
            "file",
            "well",
            "sample_id",
            "patient_id",
            "panel",
            "timepoint",
            "is_control",
            "fmo_for",
            "control_group",
            "background_sample",
            "blood_volume_ml",
            "anchor",
            "anchor_set"
        ),
        # Recognised by name here so that the sheet needs no translation step. A
        # German header still works: it is resolved through default_column_map()
        # exactly as in a standalone patient table.
        subject = c(
            "patient_id",
            "date_of_birth",
            "sex",
            "age_years",
            "height_cm",
            "weight_kg",
            "infection_focus",
            "cohort",
            "wbc_per_ul"
        ),
        count_prefix = "count."
    )
}

#' Resolve one canonical column name against a sheet's headers
#'
#' Accepts the canonical spelling and every alias in `column_map`, so a sheet
#' exported in German resolves without being translated first.
#' @param nms character vector of the sheet's column names.
#' @param canon canonical name to look for.
#' @param column_map The column map. Default `default_column_map()`.
#' @return index into `nms`, or NA.
#' @keywords internal
match_sheet_column <- function(nms, canon, column_map = default_column_map()) {
    cands <- unique(c(canon, column_map[[canon]]))
    for (cd in cands) {
        j <- which(tolower(trimws(nms)) == tolower(cd))
        if (length(j)) return(j[1])
    }
    NA_integer_
}

#' Check that a subject attribute does not disagree between a patient's rows
#'
#' @param df the sheet.
#' @param key character vector of patient identifiers, one per row.
#' @param cols subject columns present in the sheet.
#' @return invisible TRUE, or stops naming every conflict.
#' @keywords internal
assert_subject_consistent <- function(
    df,
    key,
    cols,
    what = "the sample sheet"
) {
    bad <- character(0)
    for (cn in cols) {
        v <- trimws(as.character(df[[cn]]))
        v[is.na(v) | !nzchar(v)] <- NA_character_
        sp <- split(v, key)
        for (p in names(sp)) {
            u <- unique(stats::na.omit(sp[[p]]))
            if (length(u) > 1L) {
                bad <- c(
                    bad,
                    sprintf(
                        "  %s / %s: %s",
                        p,
                        cn,
                        paste(sort(u), collapse = " vs ")
                    )
                )
            }
        }
    }
    if (length(bad)) {
        stop(
            what,
            " gives conflicting values for the same subject.\n",
            "  A subject attribute repeats on every row of that subject, so ",
            "the ",
            "rows must agree.\n",
            paste(utils::head(bad, 20), collapse = "\n"),
            if (length(bad) > 20) {
                sprintf("\n  ... and %d more", length(bad) - 20)
            } else {
                ""
            },
            call. = FALSE
        )
    }
    invisible(TRUE)
}

#' Read a number written in a spreadsheet's own locale
#'
#' Spreadsheets export what a cell displays, thousands separators included,
#' and a count in cells/uL is routinely above 1,000. Replacing every comma by a
#' point read "1,500" as 1.5, and "1.500" is 1.5 to as.numeric(): a thousandfold
#' error either way. The delimiter tells the conventions apart, as the export
#' that wrote the file followed one: a semicolon-separated file is written with
#' decimal commas and points between thousands, a comma-separated one with
#' decimal points and commas between thousands. Only a separator in thousands
#' position (groups of exactly three digits) is removed.
#' @param x values as read.
#' @param delim the sheet's delimiter.
#' @return numeric vector.
#' @keywords internal
parse_sheet_number <- function(x, delim = ",") {
    v <- trimws(as.character(x))
    if (identical(delim, ";")) {
        th <- grepl("^-?[0-9]{1,3}([.][0-9]{3})+(,[0-9]+)?$", v)
        v[th] <- gsub(".", "", v[th], fixed = TRUE)
        v <- sub(",", ".", v, fixed = TRUE)
    } else {
        th <- grepl("^-?[0-9]{1,3}(,[0-9]{3})+([.][0-9]+)?$", v)
        v[th] <- gsub(",", "", v[th], fixed = TRUE)
        v <- sub(",", ".", v, fixed = TRUE)
    }
    suppressWarnings(as.numeric(v))
}

#' Read the unified sample sheet
#'
#' One row per acquired file. Splits into the three structures the pipeline
#' consumes, applying the same coercions as the separate loaders so that a study
#' analysed either way produces the same numbers.
#'
#' @param path Path to the sheet (CSV or TSV; delimiter and encoding detected).
#' @param fcs_files The fcs files being analysed, for the coverage check.
#' @param column_map The column map. Default `default_column_map()`.
#' @param value_map The value map. Default `default_value_map()`.
#' @param reference_date The reference date. Default `Sys.Date()`.
#' @param count_unit "cells/uL" or "cells/mL"; the latter is divided by 1000.
#' @return list(smap, patients, counts, study_columns)
#' @examples
#' set.seed(1)
#' paths <- simulate_cohort(tempfile("cohort"), n_donors = 4, n_cells = 500)
#' s <- read_samplesheet(
#'     paths$samples,
#'     list.files(paths$fcs, full.names = TRUE)
#' )
#' s$smap
#' s$patients
#' @export
read_samplesheet <- function(
    path,
    fcs_files,
    column_map = default_column_map(),
    value_map = default_value_map(),
    reference_date = Sys.Date(),
    count_unit = "cells/uL"
) {
    S <- samplesheet_columns()

    # Same delimiter and encoding detection as the patient table: a sheet
    # assembled in a German Excel is semicolon-separated latin1, and failing on
    # it would push the user back to hand-editing the very file this format
    # exists to simplify.
    raw <- readLines(path, warn = FALSE, n = 5L)
    delim <- if (
        mean(lengths(regmatches(raw, gregexpr(";", raw)))) >
            mean(lengths(regmatches(raw, gregexpr(",", raw))))
    ) {
        ";"
    } else {
        ","
    }
    if (grepl("[.]tsv$|[.]tab$", path, ignore.case = TRUE)) {
        delim <- "\t"
    }
    test <- tryCatch(
        readLines(path, warn = FALSE, encoding = "UTF-8"),
        error = function(e) NULL
    )
    # U+FFFD is the replacement character. It shows that the bytes were not
    # valid UTF-8 and were replaced before, which validUTF8() below cannot
    # detect. Written with intToUtf8(), because the source of a package must be
    # ASCII.
    repl_char <- intToUtf8(0xFFFDL)
    enc <- if (
        is.null(test) ||
            any(grepl(repl_char, test, fixed = TRUE)) ||
            any(!validUTF8(test))
    ) {
        "latin1"
    } else {
        "UTF-8"
    }
    df <- read.csv(
        path,
        sep = delim,
        fileEncoding = enc,
        check.names = FALSE,
        stringsAsFactors = FALSE,
        na.strings = c("", "NA", "na")
    )
    names(df) <- trimws(names(df))
    if (!nrow(df)) {
        stop("the sample sheet has no data rows", call. = FALSE)
    }
    log_msg(
        "  sample sheet: ",
        nrow(df),
        " row(s), ",
        ncol(df),
        " column(s) (",
        delim,
        "-separated, ",
        enc,
        ")"
    )

    # ---- acquisition half, which becomes the sample map ----------------------
    jf <- match_sheet_column(
        names(df),
        "file",
        list(file = c("file", "filename", "File", "Dateiname"))
    )
    if (is.na(jf)) {
        stop(
            "the sample sheet must contain a 'file' column naming each FCS ",
            "file",
            call. = FALSE
        )
    }
    smap <- data.frame(
        file = basename(trimws(as.character(df[[jf]]))),
        stringsAsFactors = FALSE
    )
    for (cn in setdiff(S$acquisition, "file")) {
        j <- which(tolower(names(df)) == cn)
        if (length(j)) smap[[cn]] <- df[[j[1]]]
    }
    # patient_id is the join key for everything subject-level, and is resolved
    # through the alias map so a sheet headed "Patient ID" works unchanged.
    if (!"patient_id" %in% names(smap)) {
        jp <- match_sheet_column(names(df), "patient_id", column_map)
        if (!is.na(jp)) smap$patient_id <- df[[jp]]
    }
    if (any(duplicated(smap$file))) {
        stop(
            "duplicate file entries in the sample sheet: ",
            paste(unique(smap$file[duplicated(smap$file)]), collapse = ", "),
            call. = FALSE
        )
    }
    unmapped <- setdiff(basename(fcs_files), smap$file)
    if (length(unmapped)) {
        stop(
            "these input files are not in the sample sheet: ",
            paste(unmapped, collapse = ", "),
            "\n  Add a row for each, or run --write-samples to regenerate the ",
            "sheet from this directory.",
            call. = FALSE
        )
    }
    if ("is_control" %in% names(smap)) {
        smap$is_control <- tolower(trimws(as.character(smap$is_control))) %in%
            c("true", "t", "yes", "y", "1")
    }

    sid <- as.character(smap$sample_id %||% smap$well %||% smap$file)

    # ---- subject half, which becomes the patient table -----------------------
    patients <- NULL
    subj <- setdiff(S$subject, "patient_id")
    present <- stats::setNames(
        vapply(
            subj,
            function(cn) {
                match_sheet_column(names(df), cn, column_map)
            },
            integer(1)
        ),
        subj
    )
    present <- present[!is.na(present)]
    if (length(present)) {
        if (!"patient_id" %in% names(smap)) {
            # Without a patient column every row is its own subject. This is
            # right for one acquisition per subject. It is reported, because
            # samples of one donor are otherwise treated as independent.
            log_msg(
                "  NOTE the sheet carries subject columns but no patient_id; ",
                "treating each file as its own subject"
            )
            smap$patient_id <- sid
        }
        pkey <- as.character(smap$patient_id)
        sub_df <- df[, unname(present), drop = FALSE]
        names(sub_df) <- names(present)
        assert_subject_consistent(sub_df, pkey, names(sub_df))
        # One row per patient: take each attribute's first non-missing value,
        # which is unambiguous only because the check above proved the rows
        # agree.
        first_present <- function(x) {
            x <- trimws(as.character(x))
            x[!nzchar(x)] <- NA_character_
            u <- stats::na.omit(x)
            if (length(u)) u[1] else NA_character_
        }
        ids <- unique(pkey)
        patients <- data.frame(patient_id = ids, stringsAsFactors = FALSE)
        for (cn in names(sub_df)) {
            patients[[cn]] <- vapply(
                ids,
                function(p) {
                    first_present(sub_df[[cn]][pkey == p])
                },
                character(1)
            )
        }
        patients <- normalise_patient_columns(
            patients,
            value_map = value_map,
            reference_date = reference_date
        )
        log_msg(
            "  ",
            nrow(patients),
            " subject(s) with ",
            ncol(patients) - 1L,
            " attribute(s): ",
            paste(setdiff(names(patients), "patient_id"), collapse = ", ")
        )
    }

    # ---- count columns, which become the absolute-count table ----------------
    counts <- NULL
    cc <- grep(paste0("^", S$count_prefix), names(df), ignore.case = TRUE)
    if (length(cc)) {
        scale_to_ul <- if (grepl("(?i)m[l]|milli", count_unit, perl = TRUE)) {
            1 / 1000
        } else {
            1
        }
        rows <- lapply(cc, function(j) {
            pop <- sub(
                paste0("(?i)^", S$count_prefix),
                "",
                names(df)[j],
                perl = TRUE
            )
            v <- parse_sheet_number(df[[j]], delim)
            ok <- !is.na(v)
            if (!any(ok)) {
                return(NULL)
            }
            data.frame(
                sample_id = sid[ok],
                sample_raw = sid[ok],
                population = pop,
                cells_per_ul = v[ok] * scale_to_ul,
                stringsAsFactors = FALSE
            )
        })
        counts <- do.call(rbind, rows)
        if (!is.null(counts)) {
            log_msg(
                "  absolute counts: ",
                length(unique(counts$population)),
                " population(s) across ",
                length(unique(counts$sample_id)),
                " sample(s), read as ",
                count_unit,
                if (scale_to_ul != 1) " (converted to cells/uL)" else ""
            )
        }
    }

    # ---- everything else is a study variable ---------------------------------
    used <- unique(c(
        names(df)[unname(present)],
        names(df)[cc],
        names(df)[jf],
        names(df)[tolower(names(df)) %in% S$acquisition]
    ))
    extra <- setdiff(names(df), used)
    if (length(extra)) {
        for (cn in extra) {
            if (!cn %in% names(smap)) smap[[cn]] <- df[[cn]]
        }
        log_msg(
            "  study variable(s) available to --group-column / ",
            "--batch-column: ",
            paste(extra, collapse = ", ")
        )
    }

    list(
        smap = smap,
        patients = patients,
        counts = counts,
        study_columns = extra
    )
}

#' Write a sample-sheet template covering every input file
#'
#' Every reserved column is written. The identifiers taken from the file names
#' are filled in and the other columns are blank. Blank columns are ignored, so
#' they can stay in the sheet or be deleted.
#'
#' `count.<Population>` columns are written only for populations named by the
#' caller. Without any, one example header is written as a comment to show the
#' format.
#'
#' @param fcs_files The fcs files.
#' @param path File path to write.
#' @param sample_ids Optional identifiers; derived from the filenames otherwise.
#' @param populations Optional population names; one `count.` column each.
#' @return invisibly, the template as a data.frame.
#' @keywords internal
write_samplesheet_template <- function(
    fcs_files,
    path,
    sample_ids = NULL,
    populations = character(0)
) {
    S <- samplesheet_columns()
    ids <- sample_ids %||%
        vapply(basename(fcs_files), derive_sample_id, "", kw = NULL)
    n <- length(fcs_files)
    blank <- rep("", n)

    # Acquisition columns: a property of this tube. They may differ between two
    # acquisitions of one patient.
    tmpl <- data.frame(
        file = basename(fcs_files),
        sample_id = ids,
        well = blank,
        patient_id = ids,
        panel = blank,
        timepoint = blank,
        is_control = "FALSE",
        fmo_for = blank,
        control_group = blank,
        background_sample = blank,
        blood_volume_ml = blank,
        anchor = blank,
        anchor_set = blank,
        stringsAsFactors = FALSE
    )

    # Subject columns: a property of the donor, repeated on each of that donor's
    # rows. cyRAVEN stops rather than choosing when two rows disagree.
    for (cn in c(
        "cohort",
        "sex",
        "age_years",
        "date_of_birth",
        "height_cm",
        "weight_kg",
        "infection_focus",
        "wbc_per_ul"
    )) {
        tmpl[[cn]] <- blank
    }

    if (length(populations)) {
        for (p in populations) {
            tmpl[[paste0(S$count_prefix, p)]] <- blank
        }
    } else {
        tmpl[[paste0(S$count_prefix, "YourPopulation")]] <- blank
    }

    write.csv(tmpl, path, row.names = FALSE, na = "")
    log_msg(
        "wrote sample sheet template: ",
        path,
        " (",
        nrow(tmpl),
        " row(s), ",
        ncol(tmpl),
        " column(s))"
    )
    log_msg(
        "  every reserved column is present and blank. Blank is ignored, so ",
        "delete what you do not have rather than filling it in"
    )
    log_msg(
        "  acquisition: sample_id, well, patient_id, panel, timepoint, ",
        "is_control, fmo_for, control_group, background_sample, ",
        "blood_volume_ml, anchor, anchor_set"
    )
    log_msg(
        "  subject: cohort, sex, age_years, date_of_birth, height_cm, ",
        "weight_kg, infection_focus, wbc_per_ul"
    )
    log_msg(
        "  count.<Population>: an externally measured count for that ",
        "population. Rename the example to a population your config declares"
    )
    log_msg(
        "  a clinical measurement (a severity score, a laboratory value, an ",
        "outcome) is NOT reserved: add it under its own name and pass it to ",
        "--clinical-columns"
    )
    log_msg(
        "  a whole-sample cell yield is a separate file, --total-counts, ",
        "because it is keyed by patient and timepoint rather than by file"
    )
    log_msg(
        "  fill in patient_id, cohort and any study variable, then re-run ",
        "with --samples ",
        path
    )
    log_msg(
        "  every column is documented in the Inputs and options article; ",
        "--check validates the sheet without running the analysis"
    )
    invisible(tmpl)
}

#' Write the demonstration cohort
#'
#' Writes 35 FCS files from the graft-versus-host disease cohort that ships with
#' flowCore, together with `samples.csv`, `panel.yaml` and `sample_map.csv`, so
#' a first run needs no data of your own and no download. This is the same
#' script the documentation has always used; the flag only saves typing its path
#' inside the image.
#'
#' @param dir directory to write into; created if absent.
#' @return invisibly, `dir`.
#' @examples
#' dir <- tempfile("demo")
#' write_demo_cohort(dir)
#' list.files(dir)
#' @export
write_demo_cohort <- function(dir) {
    script <- system.file("scripts", "demo_data.R", package = "cyRAVEN")
    if (!nzchar(script) || !file.exists(script)) {
        stop(
            "demo_data.R is not installed with this copy of cyRAVEN",
            call. = FALSE
        )
    }
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    status <- system2(
        file.path(R.home("bin"), "Rscript"),
        c(shQuote(script), shQuote(dir))
    )
    if (!identical(as.integer(status), 0L)) {
        stop(
            "writing the demonstration cohort failed (exit status ",
            status,
            ")",
            call. = FALSE
        )
    }
    invisible(dir)
}

#' Write the annotated config template
#'
#' Copies the commented example configuration, which declares populations,
#' functional marker blocks and ratios, to `path` so it can be edited.
#'
#' @param path file to write; an existing file is not overwritten.
#' @return invisibly, `path`.
#' @examples
#' file <- tempfile(fileext = ".yaml")
#' write_config_template(file)
#' head(readLines(file), 10)
#' @export
write_config_template <- function(path) {
    src <- system.file(
        "examples",
        "analysis_template.yaml",
        package = "cyRAVEN"
    )
    if (!nzchar(src) || !file.exists(src)) {
        stop(
            "analysis_template.yaml is not installed with this copy of cyRAVEN",
            call. = FALSE
        )
    }
    if (file.exists(path)) {
        stop(
            path,
            " already exists; remove it or choose another name",
            call. = FALSE
        )
    }
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    if (!file.copy(src, path)) {
        stop("could not write ", path, call. = FALSE)
    }
    message(
        "wrote the config template to ",
        path,
        "\nedit the populations: section, then run with --check"
    )
    invisible(path)
}
