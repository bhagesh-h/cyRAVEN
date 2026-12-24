# Acquisition-day design
#
# Cramer's V says how strongly batch and group overlap, but not which comparison
# is affected. The table by day shows it, for example when no sample of one
# patient group shares an acquisition day with a control. No correction can
# separate such a group from the state of the instrument at that time.
#
# The date is always read from $DATE, because a declared batch column is not
# always an acquisition batch (it can be the well, for example).
#
# The dates of the controls are listed because a cut taken from an FMO or
# unstained tube assumes that the tube was acquired under the same conditions as
# the sample.
#
# This is a report only. No cut, test or correction changes.

#' Parse an FCS `$DATE` value
#'
#' FCS 3.x writes `dd-mmm-yyyy` (`23-JUN-2026`); FCS 2.0 files often carry a
#' two-digit year, and some writers use ISO `yyyy-mm-dd`. Month names are
#' matched against English abbreviations directly, so the result does not
#' depend on the locale. Anything else, and impossible dates, give `NA`.
#'
#' @param x Character vector of `$DATE` values.
#' @return A `Date` vector the length of `x`.
#' @keywords internal
parse_fcs_date <- function(x) {
    x <- trimws(as.character(x))
    out <- rep(as.Date(NA_character_), length(x))
    m <- regmatches(
        x,
        regexec(
            "^(\\d{1,2})[-/ ]([A-Za-z]{3})[A-Za-z]*[-/ ](\\d{2}|\\d{4})$",
            x
        )
    )
    for (i in which(lengths(m) == 4L)) {
        mon <- match(tolower(m[[i]][3]), tolower(month.abb))
        y <- as.integer(m[[i]][4])
        if (y < 100L) {
            y <- y + if (y < 70L) 2000L else 1900L
        }
        if (!is.na(mon)) {
            out[i] <- as.Date(
                sprintf("%04d-%02d-%02d", y, mon, as.integer(m[[i]][2])),
                format = "%Y-%m-%d"
            )
        }
    }
    iso <- is.na(out) & grepl("^\\d{4}-\\d{2}-\\d{2}", x)
    out[iso] <- as.Date(substr(x[iso], 1L, 10L), format = "%Y-%m-%d")
    out
}

#' Acquisition date of every read file
#'
#' @param reads Named list of reads, each with `$keywords`.
#' @return Named character vector, sample id to the raw `$DATE` (NA if absent).
#' @keywords internal
acquisition_dates <- function(reads) {
    vapply(
        reads,
        function(r) {
            k <- r$keywords
            as.character(k[["$DATE"]] %||% k[["DATE"]] %||% NA_character_)[1]
        },
        character(1)
    )
}

#' Samples per acquisition day, and the overlap of days and groups
#'
#' One row per acquisition date: samples and controls acquired that day, the
#' samples of each group and timepoint, and the declared batch levels present.
#' The checks name the facts the table implies:
#'
#' * `shared_dates`: for each group against the reference group (every pair
#'   when there is none), the number of dates holding both. Zero means a
#'   difference between the two cannot be separated from acquisition date by
#'   any method.
#' * `outside_reference_dates`: a group whose every sample was acquired before
#'   the reference group's first sample or after its last, so drift seen in the
#'   reference group cannot be carried over to it.
#' * `declared_batch_spans_dates`: the declared batch column has a level
#'   acquired on more than one date.
#' * `control_date_distance`: days from each sample to the nearest control
#'   acquisition.
#' * `dates_unparsed`: `$DATE` values that could not be read as dates; they are
#'   kept as labels and left out of the date-ordered checks.
#'
#' @param date_raw Named character vector, sample id to raw `$DATE`; controls
#'   included.
#' @param is_control Named logical vector, sample id to control status.
#' @param group_of Named vector, sample id to study group, or NULL.
#' @param timepoint_of Named vector, sample id to timepoint, or NULL.
#' @param batch_of Named vector, sample id to the declared batch, or NULL.
#' @param batch_name Name of the declared batch column, for the statements.
#' @param reference Reference group, or NULL.
#' @return list(table, checks), or NULL when no file carries a date.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' dates <- vapply(x$reads, function(r) r$keywords[["$DATE"]], "")
#' d <- acquisition_design(dates, group_of = x$group_of)
#' d$table
#' d$checks
#' @export
acquisition_design <- function(
    date_raw,
    is_control = NULL,
    group_of = NULL,
    timepoint_of = NULL,
    batch_of = NULL,
    batch_name = "batch",
    reference = NULL
) {
    date_raw <- date_raw[!is.na(date_raw) & nzchar(trimws(date_raw))]
    if (!length(date_raw)) {
        return(NULL)
    }
    ids <- names(date_raw)
    pick <- function(v) {
        if (is.null(v)) {
            rep(NA_character_, length(ids))
        } else {
            as.character(unname(v[ids]))
        }
    }
    ctrl <- if (is.null(is_control)) {
        rep(FALSE, length(ids))
    } else {
        vapply(ids, function(s) isTRUE(is_control[s]), logical(1))
    }
    d <- data.frame(
        sample_id = ids,
        date_raw = unname(date_raw),
        date = parse_fcs_date(date_raw),
        control = unname(ctrl),
        group = pick(group_of),
        timepoint = pick(timepoint_of),
        batch = pick(batch_of),
        stringsAsFactors = FALSE
    )
    d$key <- ifelse(is.na(d$date), d$date_raw, format(d$date, "%Y-%m-%d"))
    smp <- d[!d$control, , drop = FALSE]

    # ---- the table -----------------------------------------------------------
    keys <- unique(d$key[order(d$date, d$key, na.last = TRUE)])
    tab <- data.frame(
        acquisition_date = keys,
        fcs_date = d$date_raw[match(keys, d$key)],
        n_samples = vapply(keys, function(k) sum(smp$key == k), integer(1)),
        n_controls = vapply(
            keys,
            function(k) sum(d$control & d$key == k),
            integer(1)
        ),
        stringsAsFactors = FALSE,
        row.names = NULL
    )
    .count_cols <- function(v, prefix) {
        lv <- sort(unique(stats::na.omit(v[nzchar(v)])))
        for (l in lv) {
            tab[[paste0(prefix, l)]] <<- vapply(
                keys,
                function(k) {
                    sum(smp$key == k & v == l, na.rm = TRUE)
                },
                integer(1)
            )
        }
    }
    .count_cols(smp$group, "group_")
    .count_cols(smp$timepoint, "timepoint_")
    if (any(!is.na(smp$batch))) {
        tab[[paste0(batch_name, "_levels")]] <- vapply(
            keys,
            function(k) {
                b <- sort(unique(stats::na.omit(smp$batch[smp$key == k])))
                paste(b, collapse = ";")
            },
            character(1)
        )
    }

    # ---- the checks ----------------------------------------------------------
    checks <- list()
    .add <- function(check, subject, value, statement) {
        checks[[length(checks) + 1L]] <<- data.frame(
            check = check,
            subject = subject,
            value = value,
            statement = statement,
            stringsAsFactors = FALSE
        )
    }
    gr <- sort(unique(stats::na.omit(smp$group[nzchar(smp$group)])))
    if (length(gr) > 1L) {
        ref <- if (!is.null(reference) && reference %in% gr) reference else NULL
        pairs <- if (!is.null(ref)) {
            lapply(setdiff(gr, ref), function(g) c(g, ref))
        } else {
            utils::combn(gr, 2L, simplify = FALSE)
        }
        for (p in pairs) {
            ka <- unique(smp$key[smp$group %in% p[1]])
            kb <- unique(smp$key[smp$group %in% p[2]])
            n <- length(intersect(ka, kb))
            .add(
                "shared_dates",
                paste(p[1], "vs", p[2]),
                n,
                if (n == 0L) {
                    sprintf(
                        paste(
                            "%s and %s share no acquisition date: a difference",
                            "between them cannot be separated from acquisition",
                            "date by correction or by a stratified test"
                        ),
                        p[1],
                        p[2]
                    )
                } else {
                    sprintf(
                        "%s and %s share %d of %d acquisition date(s)",
                        p[1],
                        p[2],
                        n,
                        length(union(ka, kb))
                    )
                }
            )
        }
        if (!is.null(ref)) {
            rd <- smp$date[smp$group %in% ref & !is.na(smp$date)]
            if (length(rd)) {
                for (g in setdiff(gr, ref)) {
                    gd <- smp$date[smp$group %in% g & !is.na(smp$date)]
                    if (!length(gd)) {
                        next
                    }
                    if (min(gd) > max(rd)) {
                        .add(
                            "outside_reference_dates",
                            g,
                            sum(smp$group %in% g & !is.na(smp$date)),
                            sprintf(
                                paste(
                                    "every sample of %s was acquired after",
                                    "the last sample of %s (%s); drift seen",
                                    "in %s cannot be carried over to it"
                                ),
                                g,
                                ref,
                                format(max(rd)),
                                ref
                            )
                        )
                    } else if (max(gd) < min(rd)) {
                        .add(
                            "outside_reference_dates",
                            g,
                            sum(smp$group %in% g & !is.na(smp$date)),
                            sprintf(
                                paste(
                                    "every sample of %s was acquired before",
                                    "the first sample of %s (%s); drift seen",
                                    "in %s cannot be carried over to it"
                                ),
                                g,
                                ref,
                                format(min(rd)),
                                ref
                            )
                        )
                    }
                }
            }
        }
    }
    if (any(!is.na(smp$batch))) {
        nb <- tapply(smp$key, smp$batch, function(k) length(unique(k)))
        if (length(nb) && max(nb) > 1L) {
            w <- names(nb)[which.max(nb)]
            .add(
                "declared_batch_spans_dates",
                batch_name,
                as.integer(max(nb)),
                sprintf(
                    paste(
                        "'%s' level %s spans %d acquisition dates (%d of %d",
                        "levels span more than one); if acquisition is the",
                        "batch effect to examine, the dates are examined as",
                        "well"
                    ),
                    batch_name,
                    w,
                    max(nb),
                    sum(nb > 1L),
                    length(nb)
                )
            )
        }
    }
    cd <- d$date[d$control & !is.na(d$date)]
    sd <- smp$date[!is.na(smp$date)]
    if (length(cd) && length(sd)) {
        dist <- vapply(
            as.numeric(sd),
            function(x) min(abs(x - as.numeric(cd))),
            numeric(1)
        )
        .add(
            "control_date_distance",
            "controls",
            max(dist),
            sprintf(
                paste(
                    "controls were acquired on %s; samples lie a median of %g",
                    "and up to %g days from the nearest control acquisition"
                ),
                paste(format(sort(unique(cd))), collapse = ", "),
                stats::median(dist),
                max(dist)
            )
        )
    }
    nu <- sum(is.na(d$date))
    if (nu) {
        .add(
            "dates_unparsed",
            "$DATE",
            nu,
            sprintf(
                "%d $DATE value(s) could not be read as dates (e.g. '%s'); kept as labels",
                nu,
                d$date_raw[is.na(d$date)][1]
            )
        )
    }
    list(
        table = tab,
        checks = if (length(checks)) {
            do.call(rbind, checks)
        } else {
            data.frame(
                check = character(0),
                subject = character(0),
                value = numeric(0),
                statement = character(0)
            )
        }
    )
}
