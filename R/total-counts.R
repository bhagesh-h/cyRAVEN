# External total cell counts per sample (--total-counts)
#
# Three kinds of external counts are kept apart:
# * --absolute-counts: a measured number per population and sample. It is not
#   multiplied by a result of this pipeline.
# * wbc_per_ul: one blood leukocyte concentration per patient. It cannot differ
#   between the timepoints of a patient.
# * --total-counts: the total number of cells per acquisition (PBMC yield,
#   viable count), keyed by patient and timepoint.
#
# Percentages sum to 100, so they cannot show whether a population expanded or
# the others contracted, and the centred log-ratio (stats-compositional.R) does
# not change this. A share multiplied by the total gives a cell number. In
# severe infection, for example, all lymphocyte populations can fall together.
#
# This is a dual-platform calculation, and the errors of both numbers enter the
# product. Interlaboratory studies report coefficients of variation of about
# 20-33% for dual-platform and 10-16% for single-platform bead counting. The
# numbers therefore have their own columns and their own test, and every table
# records how they were obtained.
#
# Expected layout (wide, one block per timepoint, as exported from Excel):
#
#     d0      |                   |  | d3      |          ...  <- block labels
#     Patient | PBMC count x 10^6 |  | Patient | PBMC ...      <- block headers
#     PT_016  | 15                |  | PT_016  | -             <- one row/patient
#
# A single block without a timepoint row is accepted as well and is joined on
# the patient alone. "-", blanks and other text mean "not measured" and are left
# out. They are not read as zero.

#' Normalize any --total-counts input down to one CSV on disk
#'
#' Works like `absolute_counts_to_csv()`: the input is converted once and the
#' result is written to outdir, where it can be opened.
#' @param path File path.
#' @param outdir Directory to write outputs to.
#' @return the path of the CSV file written.
#' @keywords internal
total_counts_to_csv <- function(path, outdir) {
    ext <- tolower(tools::file_ext(path))
    grid <- switch(
        ext,
        xlsx = ,
        xls = {
            if (!requireNamespace("readxl", quietly = TRUE)) {
                stop(
                    "--total-counts points at an Excel file, which needs the ",
                    "'readxl' ",
                    "package.\n  run:  install.packages(\"readxl\")",
                    call. = FALSE
                )
            }
            # col_types = "text": the block-label row, the header row and the
            # numeric body all share the same columns, so letting readxl infer
            # one type per column would turn two of the three into NA.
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
            "--total-counts: unrecognized extension '.",
            ext,
            "' (expected .xlsx, .xls, .csv or .tsv)",
            call. = FALSE
        )
    }
    csv_path <- out_file(outdir, "total_counts_raw.csv")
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
    log_msg("  --total-counts: normalized ", basename(path), " -> ", csv_path)
    csv_path
}

#' Read the multiplier out of a count column's own header text
#'
#' "PBMC count x 10^6" and "PBMC count" differ by a factor of a million. The
#' multiplier is read from the header. Without one the values are taken as they
#' are, and a message names the header so that it can be checked.
#' @param txt Header text of the count column.
#' @return list(scale, label)
#' @keywords internal
total_counts_scale <- function(txt) {
    # The multiplication sign is written as an escape rather than literally:
    # R CMD check requires package R code to be ASCII, and a spreadsheet header
    # reading "PBMC count x 10^6" may use either character for the x.
    t1 <- gsub("\u00d7", "x", tolower(txt %||% ""))
    exp10 <- if (grepl("10\\s*\\^?\\s*12|e12", t1)) {
        12L
    } else if (grepl("10\\s*\\^?\\s*9|e9|billion", t1)) {
        9L
    } else if (grepl("10\\s*\\^?\\s*6|e6|million|mio", t1)) {
        6L
    } else if (grepl("10\\s*\\^?\\s*3|e3|thousand", t1)) {
        3L
    } else {
        NA_integer_
    }
    if (is.na(exp10)) {
        list(scale = 1, label = NA_character_)
    } else {
        list(scale = 10^exp10, label = paste0("10^", exp10))
    }
}

#' Parse the normalized CSV into long format: patient_raw, timepoint,
#' total_cells
#'
#' Blocks are located by their header cell rather than by a fixed column
#' offset, because the spacer columns between blocks are a formatting choice
#' that varies between two exports of the same sheet.
#' @param csv_path The csv path.
#' @return a data.frame with `patient_raw`, `timepoint` and `total_cells`; the
#'   attribute `scale_label` holds the unit that was read.
#' @keywords internal
parse_total_counts_csv <- function(csv_path) {
    grid <- as.matrix(utils::read.csv(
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
            "--total-counts: fewer than two rows; expected a header row and ",
            "at least one data row",
            call. = FALSE
        )
    }
    # trimws() on a matrix goes through sub(), which drops dim. Restore it.
    dm <- dim(grid)
    grid[is.na(grid)] <- ""
    grid <- trimws(grid)
    dim(grid) <- dm

    # The header row is the one carrying the subject-key label. Searched over
    # the first few rows rather than assumed to be row 1, because a blocked
    # sheet puts the timepoint labels above it.
    key_pat <- "^(patient|patient.?id|subject|sample|sample.?id|id|donor)$"
    hdr_row <- NA_integer_
    for (i in seq_len(min(6L, nrow(grid)))) {
        if (any(grepl(key_pat, tolower(grid[i, ])))) {
            hdr_row <- i
            break
        }
    }
    if (is.na(hdr_row)) {
        stop(
            "--total-counts: no header row found. Expected a row containing a ",
            "cell reading 'Patient' (or Subject/Sample/Donor/ID) above the ",
            "identifiers.",
            call. = FALSE
        )
    }
    if (hdr_row == nrow(grid)) {
        stop(
            "--total-counts: the header row is the last row; there are no ",
            "data rows",
            call. = FALSE
        )
    }

    key_cols <- which(grepl(key_pat, tolower(grid[hdr_row, ])))
    blk_row <- if (hdr_row > 1L) hdr_row - 1L else NA_integer_
    body <- grid[seq.int(hdr_row + 1L, nrow(grid)), , drop = FALSE]
    is_num <- function(x) {
        suppressWarnings(!is.na(as.numeric(x)) & nzchar(trimws(x)))
    }

    blocks <- lapply(seq_along(key_cols), function(b) {
        kc <- key_cols[b]
        end <- if (b < length(key_cols)) key_cols[b + 1L] - 1L else ncol(grid)
        if (kc + 1L > end) {
            return(NULL)
        }
        # The value column is the first column right of the key within this
        # block that has a header and at least one number, so a column with
        # notes may lie between them.
        vc <- NA_integer_
        for (j in seq.int(kc + 1L, end)) {
            if (nzchar(grid[hdr_row, j]) && any(is_num(body[, j]))) {
                vc <- j
                break
            }
        }
        if (is.na(vc)) {
            return(NULL)
        }
        tp <- if (!is.na(blk_row)) {
            lab <- grid[blk_row, seq_len(kc)]
            lab <- lab[nzchar(lab)]
            if (length(lab)) lab[length(lab)] else NA_character_
        } else {
            NA_character_
        }
        list(
            key_col = kc,
            val_col = vc,
            timepoint = tp,
            header = grid[hdr_row, vc]
        )
    })
    blocks <- Filter(Negate(is.null), blocks)
    if (!length(blocks)) {
        stop(
            "--total-counts: found the header row but no column beneath it ",
            "holds a number. Check that a count column sits beside each ",
            "identifier column.",
            call. = FALSE
        )
    }

    sc <- total_counts_scale(blocks[[1]]$header)
    if (is.na(sc$label)) {
        log_msg(
            "  NOTE --total-counts: no multiplier found in the count header ('",
            blocks[[1]]$header,
            "'); values are taken as they stand. If the sheet means millions ",
            "of cells, VERIFY that before quoting any cells_absolute number."
        )
    } else {
        log_msg(
            "  --total-counts: header '",
            blocks[[1]]$header,
            "' -> multiplying by ",
            sc$label
        )
    }

    rows <- lapply(blocks, function(bk) {
        key <- body[, bk$key_col]
        raw <- body[, bk$val_col]
        keep <- nzchar(key) & is_num(raw)
        if (!any(keep)) {
            return(NULL)
        }
        data.frame(
            patient_raw = unname(key[keep]),
            timepoint = if (is.na(bk$timepoint)) {
                NA_character_
            } else {
                bk$timepoint
            },
            total_cells = unname(as.numeric(raw[keep])) * sc$scale,
            stringsAsFactors = FALSE
        )
    })
    out <- do.call(rbind, rows)
    if (is.null(out) || !nrow(out)) {
        stop(
            "--total-counts: every data cell was blank, '-' or non-numeric",
            call. = FALSE
        )
    }

    # A yield of zero is almost always a placeholder that survived as a number.
    # Dropped rather than propagated: it would divide the sample out of every
    # absolute figure without any error being raised anywhere.
    z <- out$total_cells <= 0
    if (any(z)) {
        log_msg(
            "  NOTE --total-counts: ",
            sum(z),
            " row(s) carry a total of zero or less and are dropped (a zero ",
            "yield and an unperformed count are not the same measurement)"
        )
        out <- out[!z, , drop = FALSE]
    }
    if (!nrow(out)) {
        stop("--total-counts: every row was zero or negative", call. = FALSE)
    }
    attr(out, "scale_label") <- sc$label
    out
}

#' Match parsed total counts to this run's sample_id, on patient and timepoint
#'
#' A yield belongs to one draw, so the same patient at d0 and d7 has two
#' measurements. If the sheet has no timepoint row, the patient alone is used,
#' and only where this is unambiguous: a patient with several acquisitions and
#' one yield without a timepoint is reported as unmatched. A yield with a
#' timepoint matches only an acquisition at that timepoint, also when the run
#' holds a single acquisition of the patient.
#' @param tc Parsed total counts.
#' @param smap Sample map joining sample_id to patient_id.
#' @return `tc` with its `sample_id` column filled in, without the rows that
#'   matched no single acquisition.
#' @keywords internal
match_total_counts_samples <- function(tc, smap) {
    if (!"patient_id" %in% names(smap)) {
        stop(
            "--total-counts needs a patient_id column in the sample sheet to ",
            "join on",
            call. = FALSE
        )
    }
    norm <- function(x) norm_id(trimws(as.character(x)))
    s_pat <- norm(smap$patient_id)
    s_tp <- if ("timepoint" %in% names(smap)) {
        norm(smap$timepoint)
    } else {
        rep("", nrow(smap))
    }

    tc$sample_id <- NA_character_
    for (i in seq_len(nrow(tc))) {
        hit <- which(s_pat == norm(tc$patient_raw[i]))
        if (!is.na(tc$timepoint[i]) && any(nzchar(s_tp[hit]))) {
            hit <- hit[s_tp[hit] == norm(tc$timepoint[i])]
        }
        if (length(hit) == 1L) tc$sample_id[i] <- smap$sample_id[hit]
    }

    bad <- tc[is.na(tc$sample_id), , drop = FALSE]
    if (nrow(bad)) {
        lab <- unique(paste0(
            bad$patient_raw,
            ifelse(is.na(bad$timepoint), "", paste0(" @", bad$timepoint))
        ))
        log_msg(
            "  NOTE --total-counts: ",
            length(lab),
            " row(s) matched no single acquisition in the sample sheet and ",
            "are dropped (either that patient is not in this run, or the ",
            "patient/timepoint pair is ambiguous): ",
            paste(utils::head(lab, 12), collapse = "; "),
            if (length(lab) > 12) " ..." else ""
        )
    }
    tc <- tc[!is.na(tc$sample_id), , drop = FALSE]

    dup <- unique(tc$sample_id[duplicated(tc$sample_id)])
    if (length(dup)) {
        stop(
            "--total-counts: ",
            length(dup),
            " acquisition(s) received more than one total (",
            paste(dup, collapse = ", "),
            "). A sample cannot have two yields; fix the source sheet.",
            call. = FALSE
        )
    }
    tc
}

#' Load, normalize, parse and sample-match a --total-counts input
#'
#' @param path File path.
#' @param smap Sample map joining sample_id to patient_id.
#' @param outdir Directory to write outputs to.
#' @return data.frame(sample_id, patient_raw, timepoint, total_cells), or NULL
#' @examples
#' file <- tempfile(fileext = ".csv")
#' writeLines(c("Patient,PBMC count x 10^6", "D01,15", "D02,9.5"), file)
#' smap <- data.frame(sample_id = c("S01", "S02"), patient_id = c("D01", "D02"))
#' out <- tempfile("counts")
#' dir.create(out)
#' load_total_counts(file, smap, out)
#' @export
load_total_counts <- function(path, smap, outdir) {
    if (is.null(smap)) {
        log_msg(
            "NOTE --total-counts requires a sample sheet (--samples or ",
            "--sample-map) for the sample_id join; skipped"
        )
        return(NULL)
    }
    csv_path <- total_counts_to_csv(path, outdir)
    tc <- parse_total_counts_csv(csv_path)
    lab <- attr(tc, "scale_label")
    tc <- match_total_counts_samples(tc, smap)
    if (!nrow(tc)) {
        log_msg("NOTE --total-counts: no rows matched any acquisition; skipped")
        return(NULL)
    }
    attr(tc, "scale_label") <- lab
    log_msg(
        "  --total-counts: ",
        nrow(tc),
        " acquisition(s) carry a total cell count (median ",
        format(
            stats::median(tc$total_cells),
            big.mark = ",",
            scientific = FALSE
        ),
        " cells)"
    )
    tc
}

#' Attach absolute cell numbers to a per-sample abundance table
#'
#' Multiplies the share of each population by the total yield of the
#' acquisition. Samples without a total keep their rows with NA, so the relative
#' and the absolute table have the same rows in the same order.
#'
#' `cells_absolute` is a separate column. The share is measured by this
#' pipeline, and the product also carries the error of the yield, which comes
#' from another instrument. A further column names the source of the yield.
#' @param ab Abundance table with sample_id and a share column.
#' @param tc Matched total counts from `load_total_counts()`.
#' @param share_col Column holding the share, in percent.
#' @return `ab` with total_cells, cells_absolute and count_basis added.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' counts <- data.frame(sample_id = x$samples$sample_id, total_cells = 5e6)
#' ab <- transform(x$freq, pct_of_gated = pct_of_cd45_pos)
#' head(attach_absolute_cells(ab, counts))
#' @export
attach_absolute_cells <- function(ab, tc, share_col = "pct_of_gated") {
    if (is.null(tc) || !nrow(tc) || is.null(ab) || !nrow(ab)) {
        return(ab)
    }
    if (!share_col %in% names(ab)) {
        return(ab)
    }
    tot <- setNames(tc$total_cells, tc$sample_id)
    ab$total_cells <- unname(tot[ab$sample_id])
    ab$cells_absolute <- ab[[share_col]] / 100 * ab$total_cells
    ab$count_basis <- ifelse(
        is.na(ab$cells_absolute),
        NA_character_,
        "dual-platform: share x external total"
    )
    ab
}
