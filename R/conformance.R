# Conformance with a baseline across runs
#
# threshold_scale_qc.csv compares each threshold with the other samples of the
# same run. It finds a single deviating tube, but not a shift of the whole run,
# for example after a laser service or with a new reagent lot.
#
# A baseline written from an accepted run records for each marker the position
# and spread of the threshold and how often a fallback was needed, and the
# frequencies of the populations. Later runs are compared with it. The result
# has its own file, so the meaning of threshold_scale_qc.csv does not change.
#
# A failure means that the cuts are no longer where they were when the baseline
# was accepted. The frequencies of the two runs should then not be compared
# before this is explained. The verdict is a note by default; --fail-on-drift
# turns it into an exit code.

#' Canonical text form of a population specification
#'
#' Used to detect that the specification itself changed between runs, which
#' makes a threshold comparison meaningless: a population defined differently is
#' a different population, however similar its frequency.
#'
#' The full text is stored rather than a hash, so a mismatch can name the
#' population that changed instead of only asserting that something did.
#'
#' @param spec population specification
#' @return named character vector, one canonical string per population
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 2)
#' spec_fingerprint(x$spec)
#' @export
spec_fingerprint <- function(spec) {
    if (!length(spec)) {
        return(character(0))
    }
    out <- vapply(
        spec,
        function(d) {
            if (!length(d)) {
                return("")
            }
            keys <- sort(setdiff(names(d), "any_of"))
            main <- paste(
                keys,
                vapply(
                    keys,
                    function(k) paste(as.character(d[[k]]), collapse = "|"),
                    character(1)
                ),
                sep = "=",
                collapse = ","
            )
            ao <- d[["any_of"]]
            if (!is.null(ao) && length(ao)) {
                ak <- sort(names(ao))
                # a grouped member is encoded with its markers, so changing
                # which marker it reads changes the fingerprint
                main <- paste0(
                    main,
                    ";any_of(",
                    paste(
                        ak,
                        vapply(
                            ak,
                            function(k) {
                                v <- ao[[k]]
                                if (is.list(v)) {
                                    km <- sort(names(v))
                                    paste0(
                                        "{",
                                        paste(
                                            km,
                                            vapply(
                                                km,
                                                function(m) {
                                                    as.character(v[[m]])[1]
                                                },
                                                character(1)
                                            ),
                                            sep = "=",
                                            collapse = "&"
                                        ),
                                        "}"
                                    )
                                } else {
                                    paste(as.character(v), collapse = "|")
                                }
                            },
                            character(1)
                        ),
                        sep = "=",
                        collapse = ","
                    ),
                    ")"
                )
            }
            main
        },
        character(1)
    )
    out[order(names(out))]
}

#' Write a conformance baseline from an accepted run
#'
#' Summaries, not cells: the file holds per-marker threshold location and
#' spread, the fallback rate, per-population frequency location and spread, and
#' the specification text. It carries no event-level data and no patient data,
#' so it can be version-controlled next to the config it describes.
#'
#' @param path destination `.rds`
#' @param thr_all the thresholds table (`thresholds_used.csv` in memory)
#' @param freq the frequency table
#' @param spec population specification
#' @param opt the resolved option list
#' @param cofactors per-panel cofactors
#' @param transforms per-panel transforms from [make_transform()]; their
#'   method and parameters are stored so a later run's cuts can be put on this
#'   run's scale (see [specification_conformance()]).
#' @return `path`, invisibly
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' file <- tempfile(fileext = ".json")
#' write_spec_baseline(file, x$thresholds, x$freq, x$spec)
#' file.exists(file)
#' @export
write_spec_baseline <- function(
    path,
    thr_all,
    freq,
    spec,
    opt = list(),
    cofactors = list(),
    transforms = list()
) {
    mk <- NULL
    thr_all <- qc_pass_rows(thr_all)
    if (!is.null(thr_all) && nrow(thr_all)) {
        key <- paste(thr_all$panel, thr_all$marker, sep = "\r")
        mk <- do.call(
            rbind,
            lapply(split(thr_all, key), function(d) {
                data.frame(
                    panel = d$panel[1],
                    marker = d$marker[1],
                    n = nrow(d),
                    median_threshold = median(d$threshold, na.rm = TRUE),
                    mad_threshold = mad(d$threshold, na.rm = TRUE),
                    fallback_rate = mean(no_minimum(d$source), na.rm = TRUE),
                    control_rate = mean(
                        control_anchored(d$source),
                        na.rm = TRUE
                    ),
                    stringsAsFactors = FALSE
                )
            })
        )
        rownames(mk) <- NULL
    }
    pp <- NULL
    if (!is.null(freq) && nrow(freq)) {
        f <- freq[
            (freq$qc_status %||% "pass") == "pass" & !freq$is_control,
            ,
            drop = FALSE
        ]
        if (nrow(f)) {
            pp <- do.call(
                rbind,
                lapply(split(f, f$population), function(d) {
                    data.frame(
                        population = d$population[1],
                        n = nrow(d),
                        median_pct = median(d$pct_of_cd45_pos, na.rm = TRUE),
                        mad_pct = mad(d$pct_of_cd45_pos, na.rm = TRUE),
                        stringsAsFactors = FALSE
                    )
                })
            )
            rownames(pp) <- NULL
        }
    }
    b <- list(
        format = 1L,
        created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
        cyraven_version = as.character(utils::packageVersion("cyRAVEN")),
        transform = opt$transform %||% "arcsinh",
        cofactors = cofactors,
        transforms = lapply(transforms, function(t) {
            list(method = t$method, params = t$params)
        }),
        spec = spec_fingerprint(spec),
        markers = mk,
        populations = pp
    )
    saveRDS(b, path)
    invisible(path)
}

#' Read a conformance baseline
#'
#' @param path path written by [write_spec_baseline()]
#' @return the baseline list
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' file <- tempfile(fileext = ".json")
#' write_spec_baseline(file, x$thresholds, x$freq, x$spec)
#' names(read_spec_baseline(file))
#' @export
read_spec_baseline <- function(path) {
    if (!file.exists(path)) {
        stop("baseline not found: ", path, call. = FALSE)
    }
    b <- readRDS(path)
    if (!is.list(b) || is.null(b$format)) {
        stop("not a cyRAVEN baseline: ", path, call. = FALSE)
    }
    b
}

#' Test this run against a baseline
#'
#' Compares the threshold of each marker with the baseline, relative to the
#' spread of that marker in the baseline, and does the same for the population
#' frequencies. The spread has a lower limit, so that a marker whose baseline
#' samples agreed closely does not fail on a small difference.
#'
#' The cuts are compared in instrument units on the baseline's scale. The
#' analysis scale is derived from each run's data, so the same cut can have a
#' different value in another run: the arcsinh cofactor of the same 30 files was
#' 261 in one version and 403 in another. Each median cut is therefore carried
#' back to instrument units with this run's transform and forward with the
#' baseline's. Where a transform cannot be rebuilt the result is "not
#' comparable".
#'
#' @param thr_all this run's thresholds table
#' @param freq this run's frequency table
#' @param spec this run's population specification
#' @param baseline the list from [read_spec_baseline()]
#' @param transform this run's transform name
#' @param z_qualify robust z above which a marker is qualified
#' @param z_fail robust z above which a marker fails
#' @param transforms this run's per-panel transforms from [make_transform()],
#'   or NULL to compare on the analysis scale only when it is unchanged.
#' @return list(markers, populations, spec_changes, summary)
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' file <- tempfile(fileext = ".json")
#' write_spec_baseline(file, x$thresholds, x$freq, x$spec)
#' # a second cohort, tested against the first
#' new <- example_cohort()
#' r <- specification_conformance(
#'     new$thresholds,
#'     new$freq,
#'     new$spec,
#'     read_spec_baseline(file)
#' )
#' r$summary
#' @export
specification_conformance <- function(
    thr_all,
    freq,
    spec,
    baseline,
    transform = "arcsinh",
    z_qualify = 3.5,
    z_fail = 6,
    transforms = NULL
) {
    verdict_of <- function(z) {
        ifelse(
            !is.finite(z),
            "not comparable",
            ifelse(z > z_fail, "fail", ifelse(z > z_qualify, "qualify", "pass"))
        )
    }

    scale_changed <- !identical(
        as.character(transform),
        as.character(baseline$transform %||% "arcsinh")
    )
    # The baseline's own transform per panel, rebuilt from what it stored.
    base_tr <- function(panel) {
        tr <- baseline$transforms[[panel]]
        if (!is.null(tr)) {
            return(rebuild_transform(tr))
        }
        cf <- suppressWarnings(as.numeric(
            baseline$cofactors[[panel]] %||% NA_real_
        ))[1]
        if (
            identical(baseline$transform %||% "arcsinh", "arcsinh") &&
                is.finite(cf) &&
                cf > 0
        ) {
            make_transform("arcsinh", cofactor = cf)
        } else {
            NULL
        }
    }
    # A cut of this run, in instrument units, on the baseline's scale; NA where
    # either transform cannot be rebuilt.
    on_baseline_scale <- function(t, panel, marker) {
        ct <- transforms[[panel]]
        bt <- base_tr(panel)
        if (is.null(ct) || is.null(bt) || !is.finite(t)) {
            return(NA_real_)
        }
        tryCatch(bt$fn(ct$inv(t, marker), marker), error = function(e) NA_real_)
    }

    # ---- specification drift, checked before anything derived from it --------
    now <- spec_fingerprint(spec)
    was <- baseline$spec %||% character(0)
    added <- setdiff(names(now), names(was))
    removed <- setdiff(names(was), names(now))
    common <- intersect(names(now), names(was))
    altered <- common[now[common] != was[common]]
    sc <- NULL
    if (length(c(added, removed, altered))) {
        sc <- data.frame(
            population = c(added, removed, altered),
            change = c(
                rep("added", length(added)),
                rep("removed", length(removed)),
                rep("redefined", length(altered))
            ),
            baseline_definition = c(
                rep(NA_character_, length(added)),
                unname(was[removed]),
                unname(was[altered])
            ),
            current_definition = c(
                unname(now[added]),
                rep(NA_character_, length(removed)),
                unname(now[altered])
            ),
            row.names = NULL,
            stringsAsFactors = FALSE
        )
    }

    # ---- per-marker threshold location ---------------------------------------
    mk <- NULL
    bm <- baseline$markers
    thr_all <- qc_pass_rows(thr_all)
    if (!is.null(thr_all) && nrow(thr_all) && !is.null(bm) && nrow(bm)) {
        key <- paste(thr_all$panel, thr_all$marker, sep = "\r")
        cur <- do.call(
            rbind,
            lapply(split(thr_all, key), function(d) {
                data.frame(
                    panel = d$panel[1],
                    marker = d$marker[1],
                    n = nrow(d),
                    median_threshold = median(d$threshold, na.rm = TRUE),
                    fallback_rate = mean(no_minimum(d$source), na.rm = TRUE),
                    control_rate = mean(
                        control_anchored(d$source),
                        na.rm = TRUE
                    ),
                    # A marker some of whose cuts were placed by hand did not
                    # conform, it was made to conform. That is a different
                    # statement and gets its own verdict below rather than being
                    # counted as agreement with the baseline.
                    n_manual = sum(d$source == "manual", na.rm = TRUE),
                    stringsAsFactors = FALSE
                )
            })
        )
        rownames(cur) <- NULL
        m <- merge(
            cur,
            bm,
            by = c("panel", "marker"),
            suffixes = c("", "_baseline"),
            all.x = TRUE
        )
        s <- pmax(m$mad_threshold, 0.25)
        mapped <- if (is.null(transforms)) {
            rep(NA_real_, nrow(m))
        } else {
            vapply(
                seq_len(nrow(m)),
                function(i) {
                    on_baseline_scale(
                        m$median_threshold[i],
                        m$panel[i],
                        m$marker[i]
                    )
                },
                numeric(1)
            )
        }
        # Where the cut could be carried to the baseline's scale it is compared
        # there, whatever the transforms; otherwise only an unchanged transform
        # is compared, on the analysis scale, as before.
        comparable <- is.finite(mapped) | !scale_changed
        cur_on_base <- ifelse(is.finite(mapped), mapped, m$median_threshold)
        z <- abs(cur_on_base - m$median_threshold_baseline) / s
        z[!comparable] <- NA_real_
        # The cuts must have been placed in the same way. If the cuts of the
        # baseline came from a control tube and those of this run from the
        # densities of the samples, or the reverse, the difference is one of
        # method. With one control for all samples the spread of the baseline is
        # zero, and a large change could pass. A baseline without control_rate
        # cannot be checked for this.
        ctl_base <- if ("control_rate_baseline" %in% names(m)) {
            m$control_rate_baseline
        } else {
            rep(NA_real_, nrow(m))
        }
        method_changed <- is.finite(ctl_base) &
            is.finite(m$control_rate) &
            abs(m$control_rate - ctl_base) >= 0.5
        mk <- data.frame(
            panel = m$panel,
            marker = m$marker,
            n_samples = m$n,
            n_samples_baseline = m$n_baseline,
            median_threshold = round(m$median_threshold, 4),
            median_threshold_on_baseline_scale = round(cur_on_base, 4),
            baseline_threshold = round(m$median_threshold_baseline, 4),
            baseline_mad = round(m$mad_threshold, 4),
            robust_z = round(z, 2),
            fallback_rate = round(m$fallback_rate, 3),
            baseline_fallback_rate = round(m$fallback_rate_baseline, 3),
            control_rate = round(m$control_rate, 3),
            baseline_control_rate = round(ctl_base, 3),
            n_manual_overrides = m$n_manual %||% 0L,
            verdict = ifelse(
                !comparable,
                "not comparable",
                ifelse(
                    (m$n_manual %||% 0L) > 0L,
                    "manually set",
                    ifelse(method_changed, "method changed", verdict_of(z))
                )
            ),
            note = ifelse(
                is.na(m$median_threshold_baseline),
                "absent from baseline",
                ifelse(
                    !comparable,
                    "transform differs from baseline",
                    ifelse(
                        (m$n_manual %||% 0L) > 0L,
                        "one or more cuts were set by hand; see override_reason in thresholds_used.csv",
                        ifelse(
                            method_changed,
                            paste0(
                                round(100 * ctl_base),
                                "% of the baseline's cuts came from a ",
                                "control tube and ",
                                round(100 * m$control_rate),
                                "% of this run's; the locations were not ",
                                "placed the same way"
                            ),
                            ifelse(
                                m$fallback_rate >
                                    (m$fallback_rate_baseline + 0.25),
                                "more samples fell back to a quantile than in the baseline",
                                NA_character_
                            )
                        )
                    )
                )
            ),
            row.names = NULL,
            stringsAsFactors = FALSE
        )
        # The column is written only when the run has an override.
        if (all((mk$n_manual_overrides %||% 0L) == 0L)) {
            mk$n_manual_overrides <- NULL
        }
        mk <- mk[order(-ifelse(is.finite(mk$robust_z), mk$robust_z, -1)), ]
    }

    # ---- per-population frequency location -----------------------------------
    pp <- NULL
    bp <- baseline$populations
    if (!is.null(freq) && nrow(freq) && !is.null(bp) && nrow(bp)) {
        f <- freq[
            (freq$qc_status %||% "pass") == "pass" & !freq$is_control,
            ,
            drop = FALSE
        ]
        if (nrow(f)) {
            cur <- do.call(
                rbind,
                lapply(split(f, f$population), function(d) {
                    data.frame(
                        population = d$population[1],
                        n = nrow(d),
                        median_pct = median(d$pct_of_cd45_pos, na.rm = TRUE),
                        stringsAsFactors = FALSE
                    )
                })
            )
            rownames(cur) <- NULL
            m <- merge(
                cur,
                bp,
                by = "population",
                suffixes = c("", "_baseline"),
                all.x = TRUE
            )
            # Floored at 0.5 percentage points: a population whose baseline
            # samples agreed to within a tenth of a point is not thereby
            # entitled to fail the run over a quarter-point move.
            s <- pmax(m$mad_pct, 0.5)
            z <- abs(m$median_pct - m$median_pct_baseline) / s
            # A population whose definition changed is not drifting, it is a
            # different population, and the z would be a category error.
            redefined <- !is.null(sc) &
                m$population %in%
                    (if (is.null(sc)) {
                        character(0)
                    } else {
                        sc$population[sc$change == "redefined"]
                    })
            pp <- data.frame(
                population = m$population,
                n_samples = m$n,
                n_samples_baseline = m$n_baseline,
                median_pct = round(m$median_pct, 3),
                baseline_pct = round(m$median_pct_baseline, 3),
                baseline_mad = round(m$mad_pct, 3),
                robust_z = round(ifelse(redefined, NA_real_, z), 2),
                verdict = ifelse(redefined, "not comparable", verdict_of(z)),
                note = ifelse(
                    redefined,
                    "definition changed since the baseline",
                    ifelse(
                        is.na(m$median_pct_baseline),
                        "absent from baseline",
                        NA_character_
                    )
                ),
                row.names = NULL,
                stringsAsFactors = FALSE
            )
            pp <- pp[order(-ifelse(is.finite(pp$robust_z), pp$robust_z, -1)), ]
        }
    }

    n_fail <- sum(c(mk$verdict, pp$verdict) == "fail", na.rm = TRUE)
    n_qual <- sum(c(mk$verdict, pp$verdict) == "qualify", na.rm = TRUE)
    n_meth <- sum(mk$verdict == "method changed", na.rm = TRUE)
    list(
        markers = mk,
        populations = pp,
        spec_changes = sc,
        summary = list(
            n_fail = n_fail,
            n_qualify = n_qual,
            n_method_changed = n_meth,
            transform_changed = scale_changed &&
                !any(mk$verdict != "not comparable", na.rm = TRUE),
            spec_changed = !is.null(sc),
            baseline_created = baseline$created %||% NA_character_
        )
    )
}
