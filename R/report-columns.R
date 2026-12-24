# Meaning of the columns
#
# The explanations are in inst/report/column_descriptions.txt, one line per
# column. They are printed below each table and shown as a tooltip on the column
# headings.
#
# Conventional cytometers measure one detector per dye and are corrected with a
# spillover matrix (compensation). Spectral ones measure the whole spectrum and
# are separated with reference spectra (unmixing). The checks are the same, and
# the report uses the word that fits the data.

#' Whether the instrument is a spectral one
#'
#' @param cyt the files' `$CYT`
#' @return logical vector; FALSE when the keyword is missing
#' @keywords internal
is_spectral_instrument <- function(cyt) {
    grepl(
        paste(
            "ID7000|SP6800|SA3800|AURORA|NORTHERN ?LIGHTS|FACSDISCOVER|DISCOVER ?(S8|A8)",
            "SYMPHONY ?A5 ?SE|A5 ?SE\\b|OPTEON|BIGFOOT|XENITH|MOSAIC",
            sep = "|"
        ),
        ifelse(is.na(cyt), "", as.character(cyt)),
        ignore.case = TRUE,
        perl = TRUE
    )
}

#' How the dyes of each file were separated
#'
#' @param status the category from [compensation_category()]
#' @param cyt the files' `$CYT`
#' @return "unmixing", "compensation", "unmixing and compensation" or
#'   "not known", one per file
#' @keywords internal
separation_method <- function(status, cyt) {
    spectral <- is_spectral_instrument(cyt) | status == "declared unmixed"
    ifelse(
        spectral & status == "applied",
        "unmixing and compensation",
        ifelse(
            spectral,
            "unmixing",
            ifelse(status == "applied", "compensation", "not known")
        )
    )
}

#' One word for the whole run
#'
#' @param method the `method` column of compensation_status.csv
#' @return "unmixing" or "compensation" when every file agrees, otherwise
#'   "compensation or unmixing"
#' @keywords internal
separation_word <- function(method) {
    m <- unique(stats::na.omit(as.character(method)))
    if (length(m) == 1L && m %in% c("unmixing", "compensation")) {
        m
    } else {
        "compensation or unmixing"
    }
}

#' The word for the run in a results directory
#' @param outdir results directory, or its `explore` subdirectory
#' @return see [separation_word()]
#' @keywords internal
separation_word_of <- function(outdir) {
    p <- c(
        output_path(outdir, "compensation_status.csv"),
        output_path(dirname(outdir), "compensation_status.csv")
    )
    p <- p[file.exists(p)]
    if (!length(p)) {
        return(separation_word(NULL))
    }
    d <- tryCatch(
        utils::read.csv(p[1], stringsAsFactors = FALSE),
        error = function(e) NULL
    )
    separation_word(d$method)
}

#' Put the run's word into a text
#'
#' `@@SEP@@` becomes the word, `@@Sep@@` the word with a capital.
#' @param x character vector
#' @param word the word; defaults to the one set by the report being written
#' @return character vector
#' @keywords internal
sep_text <- function(
    x,
    word = getOption("cyRAVEN.separation", separation_word(NULL))
) {
    cap <- paste0(toupper(substr(word, 1L, 1L)), substring(word, 2L))
    gsub("@@Sep@@", cap, gsub("@@SEP@@", word, x, fixed = TRUE), fixed = TRUE)
}

.column_notes <- new.env(parent = emptyenv())

#' The column explanations, read once
#' @return named character vector; names are "file.csv\\rcolumn", "*" for a
#'   column that means the same in every file
#' @keywords internal
column_descriptions <- function() {
    if (is.null(.column_notes$d)) {
        f <- system.file(
            "report",
            "column_descriptions.txt",
            package = "cyRAVEN"
        )
        l <- if (nzchar(f)) {
            readLines(f, encoding = "UTF-8", warn = FALSE)
        } else {
            character(0)
        }
        l <- l[nzchar(trimws(l)) & !startsWith(l, "#")]
        head <- grepl("^\\[.+\\]$", l)
        file <- c("*", sub("^\\[(.+)\\]$", "\\1", l[head]))[cumsum(head) + 1L]
        at <- regexpr(" | ", l, fixed = TRUE)
        ok <- !head & at > 0L
        .column_notes$d <- stats::setNames(
            substring(l[ok], at[ok] + 3L),
            paste(file[ok], substr(l[ok], 1L, at[ok] - 1L), sep = "\r")
        )
    }
    .column_notes$d
}

#' What the columns of one table mean
#'
#' @param file table file name, with or without a directory
#' @param cols its column names
#' @return character vector, one per column, "" where there is no explanation
#' @keywords internal
report_column_note <- function(file, cols) {
    d <- column_descriptions()
    f <- sub("_panel_[0-9]+(?=\\.csv$|_)", "", basename(file), perl = TRUE)
    # A table that is another one again (per sample, on counts) shares its
    # explanations where it has none of its own.
    like <- c(
        "functional_markers_stats.csv" = "group_comparison_stats.csv",
        "group_comparison_stats_absolute.csv" = "group_comparison_stats.csv",
        "autofluorescence_spill_samples.csv" = "residual_spillover_samples.csv",
        "cluster_gate_polygons_linear.csv" = "cluster_gate_polygons.csv",
        "external_label_polygons_linear.csv" = "cluster_gate_polygons_linear.csv"
    )
    files <- c(f, stats::na.omit(unname(like[f])), "*")
    out <- vapply(
        cols,
        function(cn) {
            k <- paste(files, cn, sep = "\r")
            k <- k[k %in% names(d)]
            if (length(k)) unname(d[k[1L]]) else column_note_by_pattern(f, cn)
        },
        character(1),
        USE.NAMES = FALSE
    )
    sep_text(out)
}

# Columns named after a marker, a group or a timepoint.
column_note_by_pattern <- function(file, cn) {
    m <- function(rx) sub(rx, "\\1", cn)
    if (grepl("^pct_pos_.", cn)) {
        return(sprintf(
            "Cells of this row that are positive for %s, as percent of all cells in the UMAP.",
            m("^pct_pos_(.+)$")
        ))
    }
    if (grepl("^pct_of_embedded_.", cn)) {
        return(sprintf(
            "Percent of all cells in the UMAP that are in this row and from %s.",
            m("^pct_of_embedded_(.+)$")
        ))
    }
    if (grepl("^frac_pos[.]", cn)) {
        return(sprintf(
            "Share of the cluster that is positive for %s, from 0 to 1.",
            m("^frac_pos[.](.+)$")
        ))
    }
    if (grepl("^median[.]", cn)) {
        return(sprintf(
            "Median %s of the cluster on the analysis scale.",
            m("^median[.](.+)$")
        ))
    }
    if (file == "acquisition_design.csv" && grepl("^(group|timepoint)_.", cn)) {
        return(sprintf(
            "Number of samples from %s measured that day.",
            m("^(?:group|timepoint)_(.+)$")
        ))
    }
    if (grepl("composition", file) && grepl("^pct_.", cn)) {
        return(sprintf(
            "Percent of the cells of %s that are in this row.",
            m("^pct_(.+)$")
        ))
    }
    if (file == "cells_umap.csv") {
        return(sprintf(
            "%s of the cell. Markers are on the analysis scale; other columns come from the sample sheet.",
            cn
        ))
    }
    if (file == "patient_metadata_english.csv") {
        return(sprintf("%s, as given in the sample sheet.", cn))
    }
    if (file == "explore_qc_clusters.csv") {
        return(sprintf("Median %s of the cluster on the analysis scale.", cn))
    }
    ""
}

#' The foldable list of columns printed under a table's description
#' @param file table file name
#' @param cols its column names
#' @return HTML, or "" when no column has an explanation
#' @keywords internal
report_column_list <- function(file, cols) {
    n <- report_column_note(file, cols)
    i <- which(nzchar(n))
    if (!length(i)) {
        return("")
    }
    paste0(
        "<details class='cols'><summary>What the columns mean</summary><dl>",
        paste0(
            "<dt>",
            html_escape(cols[i]),
            "</dt><dd>",
            html_escape(n[i]),
            "</dd>",
            collapse = ""
        ),
        "</dl></details>"
    )
}
