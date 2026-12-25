# Clinical variables against populations and markers
#
# A sample sheet can carry clinical variables that are neither the study group
# nor a covariate: a severity score, a laboratory value, an outcome. For each
# population and marker this file tests whether it changes with such a variable:
# * numeric variable (SOFA, CRP, lactate, BMI): Spearman's rho
# * two levels (survival yes/no): Wilcoxon rank-sum test and Cliff's delta
# * several levels (infection focus): Kruskal-Wallis test
# * a variable recorded at each visit of patients seen more than once: the same
#   rank tests with the patient held fixed, see clin_within_patient()
#
# Rank methods are used because clinical scores are ordinal, laboratory values
# are skewed with real outliers, and cohorts are small.
#
# Every test uses one value per sample, a frequency or a median intensity.
# Testing cells would count each cell as an independent observation.
#
# This is association and not survival analysis. A 28-day flag is tested as a
# comparison of two groups. The sheet has no follow-up time, which a
# time-to-event model needs.

#' Is a vector usable as a numeric clinical variable?
#' @param v vector.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
clin_is_numeric <- function(v) {
    v <- v[!is.na(v)]
    if (!length(v)) {
        return(FALSE)
    }
    if (is.numeric(v)) {
        return(TRUE)
    }
    suppressWarnings(all(!is.na(as.numeric(as.character(v)))))
}

#' Cliff's delta, the rank effect size for two groups
#'
#' Reported beside every two-group p-value because a p-value on nine samples
#' says mostly how many samples there were.
#' @param a,b numeric vectors.
#' @return one number between -1 and 1, or `NA` when a group is empty.
#' @keywords internal
clin_cliff <- function(a, b) {
    if (!length(a) || !length(b)) {
        return(NA_real_)
    }
    mean(outer(b, a, ">")) - mean(outer(b, a, "<"))
}

#' Epsilon-squared, the rank effect size for Kruskal-Wallis
#'
#' `H / (n - 1)`, the share of the rank variance that the grouping explains
#' (Tomczak & Tomczak 2014). It lies between 0 and 1 and has no sign, because a
#' variable with three or more levels has no direction. It has its own column
#' and is not drawn on the signed colour scale.
#' @param h Kruskal-Wallis statistic.
#' @param n total number of observations.
#' @return one number between 0 and 1, or `NA`.
#' @keywords internal
clin_epsilon2 <- function(h, n) {
    if (!is.finite(h) || !is.finite(n) || n < 2L) {
        return(NA_real_)
    }
    min(1, max(0, h / (n - 1)))
}

#' Percentile bootstrap interval for a rank effect size
#'
#' In a small cohort the interval shows how little the data restrict the effect.
#' It is approximate: below about nine observations its coverage is less than
#' 95%. Below `min_n` no interval is given.
#'
#' The random stream is restored afterwards.
#' @param stat function of an index vector returning the effect.
#' @param n number of observations to resample.
#' @param B resamples.
#' @param min_n fewest observations for an interval to be reported at all.
#' @param seed fixed so the same table always yields the same interval.
#' @return numeric vector of two, the lower and upper end of the 95% interval;
#'   both `NA` when it cannot be estimated.
#' @keywords internal
clin_boot_ci <- function(stat, n, B = 2000L, min_n = 6L, seed = 42L) {
    if (n < min_n) {
        return(c(NA_real_, NA_real_))
    }
    local_draws(seed)
    v <- vapply(
        seq_len(B),
        function(i) {
            r <- try(stat(sample.int(n, n, replace = TRUE)), silent = TRUE)
            if (inherits(r, "try-error") || !is.finite(r)) NA_real_ else r
        },
        numeric(1)
    )
    v <- v[is.finite(v)]
    # A resample that degenerates, every draw the same patient, so no variance
    # to correlate, is dropped rather than counted as zero. Too few survivors
    # means the statistic is not estimable here at all, and no interval is
    # claimed.
    if (length(v) < B * 0.5) {
        return(c(NA_real_, NA_real_))
    }
    unname(stats::quantile(v, c(0.025, 0.975), na.rm = TRUE))
}

#' Is this clinical variable a property of the patient or of the sample?
#'
#' A cohort sampled at several timepoints has two kinds of clinical variables:
#'
#' * Constant within a patient, such as age, sex or 28-day survival. The
#'   question is whether patients differ, so the samples of a patient are
#'   reduced to one value before testing. Treating them as independent would be
#'   pseudoreplication: six patients with three samples each would count as 18.
#' * Varying within a patient, such as a severity score recorded at each visit.
#'   The question is whether the population changes with the score in the same
#'   patient, so every sample is used and the patient is held fixed; see
#'   [clin_within_patient()].
#'
#' Without a patient column every sample counts as its own subject.
#' @param v named vector sample_id -> value for one clinical variable.
#' @param patient_of named vector sample_id -> patient, or NULL.
#' @return `"patient"` or `"sample"`.
#' @keywords internal
clin_variable_unit <- function(v, patient_of = NULL) {
    if (is.null(patient_of) || !length(patient_of)) {
        return("sample")
    }
    ids <- intersect(names(v), names(patient_of))
    if (!length(ids)) {
        return("sample")
    }
    pat <- unname(patient_of[ids])
    val <- v[ids]
    keep <- !is.na(pat) & !is.na(val)
    pat <- pat[keep]
    val <- val[keep]
    # Decided on the patients that were sampled more than once. Without any, the
    # design is cross-sectional and the sample is the subject.
    rep_pat <- names(which(table(pat) > 1L))
    if (!length(rep_pat)) {
        return("sample")
    }
    varies <- vapply(
        rep_pat,
        function(p) {
            length(unique(as.character(val[pat == p]))) > 1L
        },
        logical(1)
    )
    if (any(varies)) "sample" else "patient"
}

#' Wrap a caption to the width of its figure
#'
#' ggplot2 does not wrap captions and cuts off a line that is too long. About
#' seventeen characters fit in one inch at the size of the caption.
#' @param txt one or more strings, pasted together.
#' @param width_in the canvas width in inches, the same value passed to ggsave.
#' @return the text as one string with line breaks.
#' @keywords internal
cap_wrap <- function(txt, width_in) {
    n <- max(40L, floor(width_in * 17))
    paste(strwrap(paste(txt, collapse = " "), width = n), collapse = "\n")
}

#' Every category a clinical variable takes
#'
#' Sorted, blanks and missing values dropped. A figure that shows a subset of
#' the samples builds its palette from this full list, so a category keeps
#' its colour from one figure to the next.
#' @param v the variable, one value per sample.
#' @return a character vector, or NULL for a numeric variable.
#' @keywords internal
clin_levels_all <- function(v) {
    # The categories of a clinical variable across every sample it was given,
    # in sorted order. NULL for a numeric variable, which has no categories.
    if (clin_is_numeric(v)) {
        return(NULL)
    }
    x <- trimws(as.character(v))
    sort(unique(x[!is.na(x) & nzchar(x)]))
}

#' Well-separated colours for a small set of categories
#'
#' `population_colours()` returns two similar greens at three levels.
#' `study_palette` holds a few clearly different colours and is used here for
#' batches and clinical categories.
#' @param levels category labels.
#' @param colors palette.
#' @return a character vector of colours named by `levels`.
#' @keywords internal
clin_cat_palette <- function(levels, colors = fcs_colors()) {
    levels <- as.character(levels)
    base <- colors$study_palette
    # Two levels are drawn in blue and amber. The study palette starts with
    # green and red, which would read as good and bad and are hard to tell apart
    # with red-green colour blindness.
    if (length(levels) == 2L) {
        return(stats::setNames(c("#0072F0", "#FFA400"), levels))
    }
    # Six further hues that the study palette does not contain, so that twelve
    # categories can be told apart. An evenly spaced palette is added only
    # beyond that.
    extra <- c("#2B2B2B", "#8C564B", "#00A6A6", "#F28E2B", "#808000", "#1F2E7A")
    pool <- c(base, extra)
    cols <- if (length(levels) <= length(pool)) {
        pool[seq_along(levels)]
    } else {
        c(pool, grDevices::hcl.colors(length(levels) - length(pool), "Dark 3"))
    }
    stats::setNames(cols, levels)
}

#' Association between two measurements repeated within patients
#'
#' The within-subject correlation of Bland and Altman (1995, BMJ 310:446), known
#' as the repeated-measures correlation (Bakdash and Marusich 2017, Front
#' Psychol 8:456, \doi{10.3389/fpsyg.2017.00456}): each patient has an
#' intercept, and only the changes within patients are compared. It is taken on
#' ranks here ([partial_spearman_within()], [rank_f_within()]), as every other
#' test of this file is. With two levels it is the correlation with the 0/1
#' variable; with more, the rank F test of the variable after the patients.
#'
#' The visits of a patient used to be tested as independent samples. With
#' no true association, and patients who differ in both measurements, 14% of
#' p-values were below 0.05 for 12 patients with 3 visits and 27% for 8 with 6.
#' With the patient held fixed 4-6% are, from 4 patients with 2 visits up, for
#' normal and for skewed values. At 2 residual degrees of freedom (3 patients
#' with 2 visits) it was 10%, so fewer than 3 are not tested.
#'
#' @param y per-sample quantity.
#' @param x clinical variable: numeric, or a factor.
#' @param pat patient of each sample.
#' @param min_df fewest residual degrees of freedom. Default 3.
#' @return list(estimate, p.value, ci, effect, signed), or NULL where there is
#'   too little variation within patients to test. `ci` is Fisher's interval for
#'   a partial correlation, NA for more than two levels.
#' @keywords internal
clin_within_patient <- function(y, x, pat, min_df = 3L) {
    pat <- factor(pat)
    num <- is.numeric(x) || nlevels(factor(x)) == 2L
    xv <- if (is.numeric(x)) x else as.integer(factor(x))
    df <- length(y) - nlevels(pat) - (if (num) 1L else nlevels(factor(x)) - 1L)
    if (df < min_df) {
        return(NULL)
    }
    if (num) {
        r <- partial_spearman_within(xv, y, pat)
        if (!is.finite(r$rho) || !is.finite(r$p)) {
            return(NULL)
        }
        z <- atanh(max(-1 + 1e-12, min(1 - 1e-12, r$rho))) +
            c(-1, 1) * 1.959964 / sqrt(df - 1)
        return(list(
            estimate = r$rho,
            p.value = r$p,
            ci = tanh(z),
            effect = "rho within patients",
            signed = TRUE
        ))
    }
    p <- rank_f_within(y, x, pat)
    if (!is.finite(p)) {
        return(NULL)
    }
    ry <- rank(y)
    r0 <- sum(stats::residuals(stats::lm(ry ~ pat))^2)
    r1 <- sum(stats::residuals(stats::lm(ry ~ pat + factor(x)))^2)
    list(
        estimate = if (r0 > 0) max(0, 1 - r1 / r0) else NA_real_,
        p.value = p,
        ci = c(NA_real_, NA_real_),
        effect = "partial eta squared",
        signed = FALSE
    )
}

#' Associate per-sample values with clinical variables
#'
#' @param d long data frame with `sample_id`, a key column and a value column.
#' @param key_col column naming the thing measured: "population" or "marker".
#' @param value_col the per-sample quantity.
#' @param clin named list: variable -> named vector of sample_id -> value.
#' @param patient_of named vector sample_id -> patient. When given, a variable
#'   that is CONSTANT within a patient is tested on one value per patient rather
#'   than one per sample, and one that CHANGES between a patient's samples is
#'   tested within patients. See [clin_variable_unit()],
#'   [clin_within_patient()].
#' @param min_n fewest observations for a test to run at all.
#' @return data frame, one row per key x variable, BH-adjusted within variable.
#' @keywords internal
clin_associate <- function(
    d,
    key_col,
    value_col,
    clin,
    patient_of = NULL,
    min_n = 4L
) {
    if (is.null(d) || !nrow(d) || !length(clin)) {
        return(NULL)
    }
    if (!all(c("sample_id", key_col, value_col) %in% names(d))) {
        return(NULL)
    }
    d <- d[is.finite(d[[value_col]]), , drop = FALSE]
    if (!nrow(d)) {
        return(NULL)
    }

    rows <- list()
    skipped <- list()
    for (cv in names(clin)) {
        v_all <- clin[[cv]]
        numeric_cv <- clin_is_numeric(v_all)
        unit <- clin_variable_unit(v_all, patient_of)
        for (k in sort(unique(d[[key_col]]))) {
            dk <- d[d[[key_col]] == k, , drop = FALSE]
            dk <- dk[!duplicated(dk$sample_id), , drop = FALSE]
            dk$cv <- v_all[dk$sample_id]
            dk <- dk[!is.na(dk$cv), , drop = FALSE]
            dk$.pat <- if (!is.null(patient_of)) {
                unname(patient_of[dk$sample_id])
            } else {
                dk$sample_id
            }
            n_pat <- length(unique(stats::na.omit(dk$.pat)))
            # One value per patient, the median, when the variable belongs to
            # the patient. Several samples of one patient are not independent
            # observations.
            if (identical(unit, "patient")) {
                dk <- dk[!is.na(dk$.pat), , drop = FALSE]
                if (!nrow(dk)) {
                    next
                }
                agg <- stats::aggregate(
                    list(v = dk[[value_col]]),
                    by = list(.pat = dk$.pat),
                    FUN = stats::median,
                    na.rm = TRUE
                )
                first <- dk[!duplicated(dk$.pat), , drop = FALSE]
                dk <- data.frame(
                    sample_id = first$.pat[match(agg$.pat, first$.pat)],
                    .pat = agg$.pat,
                    cv = first$cv[match(agg$.pat, first$.pat)],
                    stringsAsFactors = FALSE
                )
                dk[[value_col]] <- agg$v
            }
            if (nrow(dk) < min_n) {
                next
            }
            y <- dk[[value_col]]

            # Several samples per patient and a variable that changes between
            # them: tested within patients. A sample without a patient is its
            # own subject.
            dk$.subj <- ifelse(
                is.na(dk$.pat),
                paste0("sample ", dk$sample_id),
                dk$.pat
            )
            if (identical(unit, "sample") && anyDuplicated(dk$.subj)) {
                x <- if (numeric_cv) {
                    suppressWarnings(as.numeric(as.character(dk$cv)))
                } else {
                    trimws(as.character(dk$cv))
                }
                ok <- is.finite(y) & !is.na(x)
                r <- if (length(unique(x[ok])) >= 2L) {
                    clin_within_patient(y[ok], x[ok], dk$.subj[ok])
                }
                if (is.null(r)) {
                    skipped[[cv]] <- data.frame(
                        variable = cv,
                        unit = unit,
                        reason = paste(
                            "it changes between the samples of a patient, and",
                            "there is too little change within patients to",
                            "test"
                        ),
                        levels = sprintf(
                            "%d samples of %d patients",
                            sum(ok),
                            length(unique(dk$.subj[ok]))
                        ),
                        stringsAsFactors = FALSE
                    )
                    next
                }
                nl <- length(unique(x[ok]))
                rows[[length(rows) + 1L]] <- data.frame(
                    variable = cv,
                    key = k,
                    kind = if (numeric_cv) {
                        "numeric"
                    } else if (nl == 2L) {
                        "two-level"
                    } else {
                        "multi-level"
                    },
                    test = if (r$signed) {
                        "Spearman within patients"
                    } else {
                        "Rank F within patients"
                    },
                    n = sum(ok),
                    unit = unit,
                    n_patients = length(unique(dk$.subj[ok])),
                    repeated_measures = TRUE,
                    estimate = round(r$estimate, 4),
                    effect = r$effect,
                    signed = r$signed,
                    ci_low = round(r$ci[1], 4),
                    ci_high = round(r$ci[2], 4),
                    p_value = r$p.value,
                    levels_or_range = if (numeric_cv) {
                        sprintf("%.4g to %.4g", min(x[ok]), max(x[ok]))
                    } else {
                        paste(sort(unique(x[ok])), collapse = " / ")
                    },
                    stringsAsFactors = FALSE
                )
                next
            }

            if (numeric_cv) {
                x <- suppressWarnings(as.numeric(as.character(dk$cv)))
                ok <- is.finite(x) & is.finite(y)
                if (sum(ok) < min_n || length(unique(x[ok])) < 3L) {
                    next
                }
                ct <- try(spearman_p(x[ok], y[ok]), silent = TRUE)
                if (inherits(ct, "try-error")) {
                    next
                }
                # Resample the PAIRS, not the two vectors independently: the
                # association is a property of which value went with which
                # patient, and shuffling that away would bootstrap the null
                # instead of the estimate.
                xo <- x[ok]
                yo <- y[ok]
                ci <- clin_boot_ci(
                    function(i) {
                        suppressWarnings(
                            stats::cor(xo[i], yo[i], method = "spearman")
                        )
                    },
                    length(xo)
                )
                rows[[length(rows) + 1L]] <- data.frame(
                    variable = cv,
                    key = k,
                    kind = "numeric",
                    test = "Spearman",
                    n = sum(ok),
                    unit = unit,
                    n_patients = n_pat,
                    repeated_measures = FALSE,
                    estimate = unname(round(ct$estimate, 4)),
                    effect = "rho",
                    signed = TRUE,
                    ci_low = round(ci[1], 4),
                    ci_high = round(ci[2], 4),
                    p_value = ct$p.value,
                    levels_or_range = sprintf(
                        "%.4g to %.4g",
                        min(x[ok]),
                        max(x[ok])
                    ),
                    stringsAsFactors = FALSE
                )
            } else {
                f <- factor(trimws(as.character(dk$cv)))
                if (nlevels(f) < 2L || min(table(f)) < 2L) {
                    # Reported: a level held by one subject cannot be compared
                    # with anything.
                    tb <- table(f)
                    skipped[[cv]] <- data.frame(
                        variable = cv,
                        unit = unit,
                        reason = if (nlevels(f) < 2L) {
                            "fewer than two levels with data"
                        } else {
                            "a level is held by fewer than 2 subjects"
                        },
                        levels = paste0(
                            names(tb),
                            " (",
                            as.integer(tb),
                            ")",
                            collapse = "; "
                        ),
                        stringsAsFactors = FALSE
                    )
                    next
                }
                if (nlevels(f) == 2L) {
                    a <- y[f == levels(f)[1]]
                    b <- y[f == levels(f)[2]]
                    # Exact, ties included: see R/rank-tests.R.
                    p_wt <- rank_sum_p(b, a)
                    if (!is.finite(p_wt)) {
                        next
                    }
                    # Stratified resampling, within each arm, so that both
                    # groups keep their size. The minimum applies to each arm:
                    # with fewer than four values there are too few distinct
                    # resamples for an interval.
                    ci <- if (min(length(a), length(b)) < 4L) {
                        c(NA_real_, NA_real_)
                    } else {
                        clin_boot_ci(
                            function(i) {
                                ia <- sample.int(
                                    length(a),
                                    length(a),
                                    replace = TRUE
                                )
                                ib <- sample.int(
                                    length(b),
                                    length(b),
                                    replace = TRUE
                                )
                                clin_cliff(a[ia], b[ib])
                            },
                            length(y)
                        )
                    }
                    rows[[length(rows) + 1L]] <- data.frame(
                        variable = cv,
                        key = k,
                        kind = "two-level",
                        test = "Wilcoxon rank-sum",
                        n = length(y),
                        unit = unit,
                        n_patients = n_pat,
                        repeated_measures = FALSE,
                        estimate = round(clin_cliff(a, b), 4),
                        effect = "Cliff's delta",
                        signed = TRUE,
                        ci_low = round(ci[1], 4),
                        ci_high = round(ci[2], 4),
                        p_value = p_wt,
                        levels_or_range = paste0(
                            levels(f)[1],
                            " (n=",
                            sum(f == levels(f)[1]),
                            ") vs ",
                            levels(f)[2],
                            " (n=",
                            sum(f == levels(f)[2]),
                            ")"
                        ),
                        stringsAsFactors = FALSE
                    )
                } else {
                    kw <- try(kruskal_p(y, f), silent = TRUE)
                    if (inherits(kw, "try-error")) {
                        next
                    }
                    # UNSIGNED, so no interval is drawn on the signed scale and
                    # `signed` is FALSE: three levels have a magnitude but no
                    # direction.
                    rows[[length(rows) + 1L]] <- data.frame(
                        variable = cv,
                        key = k,
                        kind = "multi-level",
                        test = "Kruskal-Wallis",
                        n = length(y),
                        unit = unit,
                        n_patients = n_pat,
                        repeated_measures = FALSE,
                        estimate = round(
                            clin_epsilon2(unname(kw$statistic), length(y)),
                            4
                        ),
                        effect = "epsilon squared",
                        signed = FALSE,
                        ci_low = NA_real_,
                        ci_high = NA_real_,
                        p_value = kw$p.value,
                        levels_or_range = paste(levels(f), collapse = " / "),
                        stringsAsFactors = FALSE
                    )
                }
            }
        }
    }
    sk <- if (length(skipped)) do.call(rbind, skipped) else NULL
    if (!is.null(sk)) {
        for (r in seq_len(nrow(sk))) {
            log_msg(
                "  NOTE clinical variable '",
                sk$variable[r],
                "' not tested: ",
                sk$reason[r],
                " (",
                if (!grepl("^it changes", sk$reason[r])) {
                    paste0(sk$unit[r], "s per level: ")
                },
                sk$levels[r],
                ")"
            )
        }
    }
    if (!length(rows)) {
        return(NULL)
    }
    out <- do.call(rbind, rows)
    attr(out, "skipped") <- sk
    names(out)[names(out) == "key"] <- key_col
    # Benjamini-Hochberg within a variable, over the populations tested against
    # it. Each clinical variable is a question of its own.
    out$p_adj_BH <- stats::ave(out$p_value, out$variable, FUN = function(p) {
        stats::p.adjust(p, method = "BH")
    })
    out$significant_BH <- out$p_adj_BH < 0.05
    # Rank tests on this many samples detect only very large effects, so the
    # absence of a significant result says little.
    out$underpowered <- out$n < 10L
    out[order(out$variable, out$p_value), , drop = FALSE]
}

#' Clinical variables against population frequencies and marker intensities
#'
#' Marker intensity is tested within a population, as in a differential-state
#' test (diffcyt-DS, Weber et al. 2019; [stats_marker_state()]). Each pair of
#' population and marker is one test, with the key `"<population>, <marker>"`.
#' The pipeline passes the pairs of functional_markers.csv, or
#' population_marker_mfi.csv where no functional block applies.
#'
#' @param freq population_frequencies table.
#' @param mfi per-sample marker medians by population, with `sample_id`,
#'   `population`, `marker` and `median_asinh` (functional_markers.csv or
#'   population_marker_mfi.csv), optional.
#' @param clin named list of clinical variables, sample_id -> value.
#' @param patient_of named vector sample_id -> patient_id, used to report an
#'   association at the donor level where a variable is a property of the donor
#'   rather than of the acquisition. NULL treats every row as its own subject.
#' @param value_col the frequency column to use.
#' @param min_n fewest samples for a test.
#' @return list(populations, markers)
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' clin <- list(
#'     age_years = setNames(x$samples$age_years, x$samples$sample_id),
#'     crp = setNames(
#'         rnorm(8, 20 + 60 * (x$samples$cohort == "patient"), 8),
#'         x$samples$sample_id
#'     )
#' )
#' a <- stats_clinical_association(x$freq, x$mfi, clin)
#' head(a$populations)
#' @export
stats_clinical_association <- function(
    freq,
    mfi = NULL,
    clin = list(),
    patient_of = NULL,
    value_col = NULL,
    min_n = 4L
) {
    if (!length(clin)) {
        return(NULL)
    }
    pop <- NULL
    if (!is.null(freq) && nrow(freq)) {
        if (is.null(value_col)) {
            value_col <- abundance_measure(freq)$col
        }
        if (value_col %in% names(freq)) {
            pop <- clin_associate(
                qc_pass_rows(freq),
                "population",
                value_col,
                clin,
                patient_of = patient_of,
                min_n = min_n
            )
        }
    }
    mk <- NULL
    if (
        !is.null(mfi) &&
            nrow(mfi) &&
            all(
                c("sample_id", "population", "marker", "median_asinh") %in%
                    names(mfi)
            )
    ) {
        d <- qc_pass_rows(mfi)
        d <- d[
            !duplicated(d[, c("sample_id", "population", "marker")]),
            ,
            drop = FALSE
        ]
        d$population_marker <- paste0(d$population, ", ", d$marker)
        mk <- clin_associate(
            d,
            "population_marker",
            "median_asinh",
            clin,
            patient_of = patient_of,
            min_n = min_n
        )
        if (!is.null(mk)) {
            key <- d[
                !duplicated(d$population_marker),
                c("population_marker", "population", "marker")
            ]
            i <- match(mk$population_marker, key$population_marker)
            mk <- data.frame(
                mk[, 1:2, drop = FALSE],
                population = key$population[i],
                marker = key$marker[i],
                mk[, -(1:2), drop = FALSE],
                check.names = FALSE,
                stringsAsFactors = FALSE
            )
        }
    }
    if (is.null(pop) && is.null(mk)) {
        return(NULL)
    }
    list(populations = pop, markers = mk)
}

#' Heatmap of clinical association across populations or markers
#'
#' The colour is the signed effect, Spearman's rho or Cliff's delta. A
#' Kruskal-Wallis result has no sign and is drawn grey with its p-value.
#' Significance is marked on the tile and does not change the colour, so a large
#' effect that is not significant can still be seen.
#' @param assoc data frame from [clin_associate()].
#' @param key_col "population" or "marker".
#' @param outfile path.
#' @param title figure title.
#' @param dpi resolution.
#' @param colors palette.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' id <- x$samples$sample_id
#' clin <- list(
#'     age_years = setNames(x$samples$age_years, id),
#'     crp = setNames(rnorm(8, 40, 10), id)
#' )
#' a <- stats_clinical_association(x$freq, clin = clin)
#' out <- tempfile(fileext = ".png")
#' fig_clinical_heatmap(a$populations, "population", out, dpi = 100)
#' file.exists(out)
#' @export
fig_clinical_heatmap <- function(
    assoc,
    key_col,
    outfile,
    title = "Clinical association",
    dpi = 200,
    colors = fcs_colors()
) {
    if (is.null(assoc) || !nrow(assoc) || !key_col %in% names(assoc)) {
        return(invisible(NULL))
    }
    d <- assoc
    d$.key <- factor(d[[key_col]], levels = sort(unique(d[[key_col]])))
    d$.var <- factor(d$variable, levels = sort(unique(d$variable)))
    # A separate column says whether the estimate has a sign. Epsilon-squared
    # for variables with several levels is finite and always positive, so it
    # must not be coloured as a direction.
    sgn <- if ("signed" %in% names(d)) {
        !is.na(d$signed) & d$signed
    } else {
        is.finite(d$estimate)
    }
    d$.eff <- ifelse(sgn & is.finite(d$estimate), d$estimate, NA_real_)
    # Built from code points rather than typed: a source file this package ships
    # has to stay ASCII for R CMD check. 03B5 is epsilon, 00B2 superscript two.
    .eps2 <- paste0(intToUtf8(c(0x03B5L, 0x00B2L)), " %.2f")
    d$.lab <- ifelse(
        sgn & is.finite(d$estimate),
        sprintf("%.2f", d$estimate),
        ifelse(
            is.finite(d$estimate),
            sprintf(.eps2, d$estimate),
            sprintf("p=%.3g", d$p_value)
        )
    )
    d$.mark <- ifelse(d$significant_BH, "*", "")

    fig <- ggplot(d, aes(.var, .key, fill = .eff)) +
        geom_tile(colour = colors$tile_border, linewidth = 0.3) +
        geom_text(
            aes(label = paste0(.lab, .mark)),
            size = 2.6,
            colour = colors$label_text
        ) +
        scale_fill_gradient2(
            low = "#2166AC",
            mid = "white",
            high = "#B2182B",
            midpoint = 0,
            na.value = colors$na_fill,
            name = "rho / delta",
            limits = c(-1, 1)
        ) +
        labs(
            title = title,
            subtitle = paste(
                "Colour: effect size. *: BH-adjusted p < 0.05 within the",
                "variable. Grey: variable with three or more levels, shown",
                "with its p-value"
            ),
            x = NULL,
            y = NULL,
            caption = paste0(
                "Rank tests with one value per sample",
                if (
                    "repeated_measures" %in%
                        names(d) &&
                        any(d$repeated_measures %in% TRUE)
                ) {
                    ", within patients where the variable changes between their samples"
                },
                ". With few samples, also\nlook at large effects that are not ",
                "significant."
            )
        ) +
        theme_cyto(9, colors = colors) +
        theme(
            axis.text.x = element_text(angle = 30, hjust = 1),
            panel.grid = element_blank(),
            legend.position = "right",
            legend.justification = "top",
            legend.direction = "vertical",
            plot.caption = element_text(
                size = 7,
                hjust = 0,
                colour = colors$caption_text
            )
        )
    safe_ggsave(
        outfile,
        plot = fig,
        width = max(7, 1.1 * nlevels(d$.var) + 3.4),
        height = max(4, 0.32 * nlevels(d$.key) + 2.2),
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}

#' Per-population detail against one clinical variable
#'
#' The heatmap says which associations are worth looking at; this shows the data
#' behind them, because a rank correlation of 0.8 on nine points can be one
#' outlier and the scatter is the only place that is visible.
#' @param freq population_frequencies table.
#' @param clin_values named vector sample_id -> value.
#' @param var_name the variable's name.
#' @param outfile path.
#' @param value_col frequency column.
#' @param ncol panels per row.
#' @param dpi resolution.
#' @param colors palette.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' age <- setNames(x$samples$age_years, x$samples$sample_id)
#' out <- tempfile(fileext = ".png")
#' fig_clinical_detail(x$freq, age, "age_years", out, dpi = 100)
#' file.exists(out)
#' @export
fig_clinical_detail <- function(
    freq,
    clin_values,
    var_name,
    outfile,
    value_col = NULL,
    ncol = 4L,
    dpi = 200,
    colors = fcs_colors()
) {
    if (is.null(freq) || !nrow(freq) || !length(clin_values)) {
        return(invisible(NULL))
    }
    if (is.null(value_col)) {
        value_col <- abundance_measure(freq)$col
    }
    if (!value_col %in% names(freq)) {
        return(invisible(NULL))
    }
    d <- qc_pass_rows(freq)
    d <- d[!duplicated(d[, c("sample_id", "population")]), , drop = FALSE]
    d$cv <- clin_values[d$sample_id]
    d <- d[!is.na(d$cv) & is.finite(d[[value_col]]), , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }
    d$.y <- d[[value_col]]
    npop <- length(unique(d$population))

    if (clin_is_numeric(d$cv)) {
        d$.x <- suppressWarnings(as.numeric(as.character(d$cv)))
        d <- d[is.finite(d$.x), , drop = FALSE]
        if (!nrow(d)) {
            return(invisible(NULL))
        }
        fig <- ggplot(d, aes(.x, .y)) +
            geom_point(
                size = 1.5,
                alpha = 0.85,
                colour = colors$accent %||% "#806600"
            ) +
            # The line is a guide for the eye. The test is Spearman's on ranks,
            # and the line is least squares on the raw values, so its slope is
            # not the tested quantity. The subtitle says so.
            geom_smooth(
                method = "lm",
                formula = y ~ x,
                se = FALSE,
                linewidth = 0.5,
                colour = colors$threshold_review %||% "firebrick"
            ) +
            facet_wrap(~population, scales = "free_y", ncol = ncol) +
            labs(
                title = paste0("Population abundance and ", var_name),
                subtitle = paste(
                    "One point per sample. The line is a linear fit; the test",
                    "is Spearman's rank correlation"
                ),
                x = var_name,
                y = value_col
            )
    } else {
        d$.x <- factor(trimws(as.character(d$cv)))
        lev <- levels(d$.x)
        # One colour per category across figures. The palette is built from all
        # categories of the variable in the cohort and then reduced to those in
        # this figure.
        lev_all <- attr(clin_values, "levels_all") %||%
            clin_levels_all(clin_values)
        lev_all <- union(lev_all, lev)
        # Labels under the panel, or a legend. Short levels such as d0/d3/d7 fit
        # below a panel of 2.6 inches. Above about 48 characters per panel
        # (levels times the longest label) the categories are shown in a shared
        # legend with the number of samples. This is decided on the full list,
        # so the figures of all visits use the same form.
        use_legend <- length(lev_all) * max(nchar(lev_all)) > 48L
        if (use_legend) {
            pal <- clin_cat_palette(lev_all, colors = colors)[lev]
            n_of <- table(d$.x[!duplicated(d$sample_id)])
            key <- stats::setNames(
                sprintf("%s (n = %d)", lev, as.integer(n_of[lev])),
                lev
            )
            fig <- ggplot(d, aes(.x, .y)) +
                geom_boxplot(
                    aes(fill = .x),
                    outlier.shape = NA,
                    alpha = 0.35,
                    colour = colors$bar_outline %||% "grey20",
                    linewidth = 0.3,
                    show.legend = FALSE
                ) +
                geom_jitter(
                    aes(colour = .x),
                    width = 0.15,
                    height = 0,
                    size = 1.6,
                    alpha = 0.9
                ) +
                scale_fill_manual(values = pal, guide = "none") +
                scale_colour_manual(
                    values = pal,
                    labels = key,
                    name = var_name,
                    drop = FALSE
                ) +
                facet_wrap(~population, scales = "free_y", ncol = ncol) +
                labs(
                    title = paste0("Population abundance by ", var_name),
                    subtitle = paste(
                        "One point per sample. Box: median and quartiles.",
                        "Colour:",
                        var_name
                    ),
                    x = NULL,
                    y = value_col
                )
        } else {
            fig <- ggplot(d, aes(.x, .y)) +
                geom_boxplot(
                    outlier.shape = NA,
                    fill = colors$na_fill %||% "grey85",
                    colour = colors$bar_outline %||% "grey20",
                    linewidth = 0.3
                ) +
                geom_jitter(
                    width = 0.15,
                    height = 0,
                    size = 1.4,
                    alpha = 0.85,
                    colour = colors$accent %||% "#806600"
                ) +
                facet_wrap(~population, scales = "free_y", ncol = ncol) +
                labs(
                    title = paste0("Population abundance by ", var_name),
                    subtitle = "One point per sample. Box: median and quartiles",
                    x = var_name,
                    y = value_col
                )
        }
    }
    fig <- fig +
        theme_cyto(8, colors = colors) +
        theme(
            panel.border = element_rect(
                colour = colors$axis_ticks,
                fill = NA,
                linewidth = 0.4
            ),
            panel.spacing = grid::unit(0.6, "lines"),
            strip.background = element_rect(
                fill = colors$grid_major,
                colour = NA
            ),
            strip.text = element_text(size = 7)
        )
    legend_rows <- 0L
    if (exists("use_legend", inherits = FALSE) && isTRUE(use_legend)) {
        # The categories are in the legend, so the axis carries no text at all.
        legend_rows <- ceiling(length(lev) / 3L)
        fig <- fig +
            guides(
                colour = guide_legend(
                    ncol = 1,
                    override.aes = list(size = 3, alpha = 1)
                )
            ) +
            theme(
                axis.text.x = element_blank(),
                axis.ticks.x = element_blank(),
                legend.position = "right",
                legend.text = element_text(size = 8),
                legend.title = element_text(size = 8, face = "bold")
            )
    }
    nr <- ceiling(npop / ncol)
    safe_ggsave(
        outfile,
        plot = fig,
        width = 2.6 * min(ncol, npop) + 1.2,
        height = 2.3 * nr + 1.1 + 0.25 * legend_rows,
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}

# Further figures
#
# * fig_clinical_forest(): the ordered effects with their bootstrap intervals.
#   In a small cohort the interval often includes zero.
# * fig_clinical_correlogram(): the correlation between the clinical variables.
#   The p-values are adjusted within each variable, so one finding can appear
#   under two correlated variables.
# * fig_clinical_landscape(): one column per sample, with the clinical variables
#   as strips above a z-scored matrix of the populations.
# * fig_clinical_trajectory(): lines per patient over the timepoints, split by
#   outcome. A box plot per timepoint would hide the direction in which a
#   patient changes.

#' Ordered effect sizes with bootstrap intervals for one clinical variable
#'
#' One row per population or marker, ordered by effect. The point is Spearman's
#' rho or Cliff's delta, the bar its 95% percentile bootstrap interval and the
#' dashed line no effect. A variable with three or more levels is drawn as
#' epsilon-squared, which has no sign, so its axis starts at zero and it has no
#' interval.
#'
#' The rows are ordered by effect and not by p-value, because a p-value also
#' depends on the number of samples.
#' @param assoc data frame from [stats_clinical_association()].
#' @param key_col "population" or "marker".
#' @param var_name which clinical variable to draw.
#' @param outfile path.
#' @param dpi resolution.
#' @param colors palette.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' clin <- list(age_years = setNames(x$samples$age_years, x$samples$sample_id))
#' a <- stats_clinical_association(x$freq, clin = clin)
#' out <- tempfile(fileext = ".png")
#' fig_clinical_forest(a$populations, "population", "age_years", out, dpi = 100)
#' file.exists(out)
#' @export
fig_clinical_forest <- function(
    assoc,
    key_col,
    var_name,
    outfile,
    dpi = 200,
    colors = fcs_colors()
) {
    if (is.null(assoc) || !nrow(assoc) || !key_col %in% names(assoc)) {
        return(invisible(NULL))
    }
    d <- assoc[
        assoc$variable == var_name & is.finite(assoc$estimate),
        ,
        drop = FALSE
    ]
    if (!nrow(d)) {
        return(invisible(NULL))
    }
    sgn <- if ("signed" %in% names(d)) {
        all(!is.na(d$signed) & d$signed)
    } else {
        TRUE
    }
    d$.key <- factor(d[[key_col]], levels = d[[key_col]][order(d$estimate)])
    d$.lo <- if ("ci_low" %in% names(d)) d$ci_low else NA_real_
    d$.hi <- if ("ci_high" %in% names(d)) d$ci_high else NA_real_
    # Three states where there is an interval to speak of, two where there is
    # not. "Survived correction" and "interval clears zero" are different claims
    # and both are weaker than they look at n < 12, so the strongest thing the
    # figure asserts is which rows are worth a second look. An unsigned effect
    # has no interval and no zero to clear, so labelling its rows "not
    # distinguished from zero" would be asserting the result of a test that was
    # never run.
    d$.sig <- if (sgn) {
        ifelse(
            !is.na(d$significant_BH) & d$significant_BH,
            "BH-adjusted p < 0.05",
            ifelse(
                is.finite(d$.lo) & is.finite(d$.hi) & (d$.lo > 0 | d$.hi < 0),
                "interval excludes zero",
                "not distinguished from zero"
            )
        )
    } else {
        ifelse(
            !is.na(d$significant_BH) & d$significant_BH,
            "BH-adjusted p < 0.05",
            "not significant after correction"
        )
    }
    key_cols <- stats::setNames(
        c(
            colors$gate_highlight %||% "#D62728",
            colors$study_palette[3] %||% "#8E44E8",
            colors$axis_ticks %||% "grey30",
            colors$axis_ticks %||% "grey30"
        ),
        c(
            "BH-adjusted p < 0.05",
            "interval excludes zero",
            "not distinguished from zero",
            "not significant after correction"
        )
    )
    eff_lab <- if (sgn) {
        unique(d$effect)[1]
    } else {
        paste(unique(d$effect)[1], "(unsigned)")
    }
    within <- "repeated_measures" %in%
        names(d) &&
        any(d$repeated_measures %in% TRUE)

    fig <- ggplot(d, aes(estimate, .key, colour = .sig))
    if (sgn) {
        fig <- fig +
            geom_vline(
                xintercept = 0,
                linetype = "dashed",
                linewidth = 0.4,
                colour = colors$axis_ticks
            ) +
            # geom_linerange rather than geom_errorbarh, which ggplot2
            # soft-deprecated in 3.5.0; the caps it would add carry no
            # information here anyway.
            geom_linerange(
                aes(xmin = .lo, xmax = .hi),
                linewidth = 0.55,
                na.rm = TRUE
            )
    }
    unit_lab <- if (
        "unit" %in% names(d) && identical(unique(d$unit)[1], "patient")
    ) {
        "patient"
    } else {
        "sample"
    }
    fig <- fig +
        geom_point(size = 2.1) +
        # The sample count sits inside the panel on the right. At Inf with the
        # default expansion it landed in the plot margin, outside the panel
        # border, which reads as a stray annotation rather than as a column of
        # the figure.
        geom_text(
            aes(
                label = paste0("n=", n, " ", unit_lab, ifelse(n == 1, "", "s"))
            ),
            x = Inf,
            hjust = 1.15,
            size = 2.3,
            colour = colors$label_text,
            show.legend = FALSE
        ) +
        scale_x_continuous(expand = expansion(mult = c(0.06, 0.16))) +
        scale_colour_manual(values = key_cols, name = NULL, drop = TRUE) +
        labs(
            title = paste0("Effect size per ", key_col, ": ", var_name),
            subtitle = if (sgn) {
                paste0(
                    "Point: effect size. Bar: 95% ",
                    if (!within) "bootstrap ",
                    "interval. Dashed line: no effect"
                )
            } else {
                paste(
                    "Size of the effect without a direction, because the",
                    "variable has three or more levels"
                )
            },
            x = eff_lab,
            y = NULL,
            caption = cap_wrap(
                if (within) {
                    c(
                        "Rank tests within patients: the variable changes between the samples",
                        "of a patient, so each patient's samples are compared with each other",
                        "and differences between patients do not count."
                    )
                } else if (sgn) {
                    c(
                        "Rank tests with one value per sample. A wide interval means that",
                        "the size of the effect is uncertain. With fewer than about nine",
                        "samples the interval itself is only approximate."
                    )
                } else {
                    c(
                        "Rank tests with one value per sample. Epsilon-squared is the share",
                        "of the rank variance explained by the variable, from 0 to 1. It does",
                        "not show which level is higher; see the box plot of this variable."
                    )
                },
                8.4
            )
        ) +
        theme_cyto(9, colors = colors) +
        theme(
            legend.position = "right",
            legend.justification = "top",
            legend.direction = "vertical",
            panel.grid.major.y = element_line(
                colour = colors$grid_major,
                linewidth = 0.3
            ),
            plot.caption = element_text(
                size = 7,
                hjust = 0,
                colour = colors$caption_text
            )
        )
    safe_ggsave(
        outfile,
        plot = fig,
        width = 8.4,
        height = max(3.4, 0.26 * nlevels(d$.key) + 2.4),
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}

#' Spearman correlation between the clinical variables themselves
#'
#' [stats_clinical_association()] adjusts p-values within each variable. If two
#' variables are correlated, an association found with both may be one finding.
#' This figure shows which variables are correlated.
#'
#' It includes numeric variables and two-level variables coded 0/1. For the
#' latter Spearman is the point-biserial correlation of the ranks. This is
#' smaller than the rank-biserial correlation: two perfectly separated groups of
#' five give 0.87 and not 1, so it cannot be compared with a Cliff's delta.
#' Variables with three or more unordered levels have no order to correlate;
#' they are left out and named in the caption.
#' @param clin named list of clinical variables, sample_id -> value.
#' @param outfile path.
#' @param dpi resolution.
#' @param colors palette.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' id <- x$samples$sample_id
#' clin <- list(
#'     age_years = setNames(x$samples$age_years, id),
#'     crp = setNames(rnorm(8, 40, 10), id),
#'     lactate = setNames(rnorm(8, 2, 0.5), id)
#' )
#' out <- tempfile(fileext = ".png")
#' fig_clinical_correlogram(clin, out, dpi = 100)
#' file.exists(out)
#' @export
fig_clinical_correlogram <- function(
    clin,
    outfile,
    dpi = 200,
    colors = fcs_colors()
) {
    if (length(clin) < 2L) {
        return(invisible(NULL))
    }
    ids <- sort(unique(unlist(lapply(clin, names))))
    if (length(ids) < 4L) {
        return(invisible(NULL))
    }
    num <- list()
    dropped <- character(0)
    for (cv in names(clin)) {
        v <- clin[[cv]][ids]
        if (clin_is_numeric(v)) {
            num[[cv]] <- suppressWarnings(as.numeric(as.character(v)))
        } else {
            f <- factor(trimws(as.character(v)))
            if (nlevels(f) == 2L) {
                # 0/1 for a two-level variable, so the coefficient is the
                # point-biserial correlation of the ranks. The level that sorts
                # first is 0, which is stated in the caption because the SIGN is
                # meaningless without it.
                num[[paste0(cv, " [", levels(f)[2], "=1]")]] <- as.numeric(f) -
                    1
            } else {
                dropped <- c(dropped, cv)
            }
        }
    }
    if (length(num) < 2L) {
        return(invisible(NULL))
    }
    m <- as.matrix(as.data.frame(num, check.names = FALSE))
    nv <- ncol(m)
    rows <- list()
    for (i in seq_len(nv)) {
        for (j in seq_len(nv)) {
            ok <- is.finite(m[, i]) & is.finite(m[, j])
            r <- NA_real_
            p <- NA_real_
            if (
                sum(ok) >= 4L &&
                    length(unique(m[ok, i])) > 1L &&
                    length(unique(m[ok, j])) > 1L
            ) {
                ct <- try(spearman_p(m[ok, i], m[ok, j]), silent = TRUE)
                if (!inherits(ct, "try-error")) {
                    r <- unname(ct$estimate)
                    p <- ct$p.value
                }
            }
            rows[[length(rows) + 1L]] <- data.frame(
                .a = colnames(m)[i],
                .b = colnames(m)[j],
                .r = r,
                .p = p,
                .n = sum(ok),
                stringsAsFactors = FALSE
            )
        }
    }
    d <- do.call(rbind, rows)
    lv <- colnames(m)
    d$.a <- factor(d$.a, levels = lv)
    d$.b <- factor(d$.b, levels = rev(lv))
    d$.absr <- ifelse(is.finite(d$.r), abs(d$.r), 0)
    diagonal <- as.character(d$.a) == as.character(d$.b)
    # The coefficient is printed only where it reached nominal significance, and
    # the circle is drawn either way: an unlabelled small circle says "measured,
    # not distinguishable from zero", which is different from a blank cell
    # saying "not measured". The diagonal is skipped, a variable correlates with
    # itself at 1.00 by construction, and printing it there collided with the
    # sample count, which is the one thing the diagonal is carrying.
    d$.lab <- ifelse(
        !diagonal & is.finite(d$.p) & d$.p < 0.05,
        sprintf("%.2f", d$.r),
        ""
    )
    # The canvas is sized from the number of variables, so the caption has to be
    # wrapped to that width and not to a constant, at three variables a
    # 108-column caption ran off the right edge and lost the end of every line.
    cell <- 0.7
    wd <- cell * nv + 3.1

    fig <- ggplot(d, aes(.a, .b)) +
        geom_point(
            aes(size = .absr, fill = .r),
            shape = 21,
            colour = colors$tile_border,
            stroke = 0.3,
            na.rm = TRUE
        ) +
        geom_text(aes(label = .lab), size = 2.4, colour = colors$label_text) +
        geom_text(
            data = d[diagonal, , drop = FALSE],
            aes(label = paste0("n=", .n)),
            size = 2.2,
            colour = colors$label_text
        ) +
        scale_fill_gradient2(
            low = "#2166AC",
            mid = "white",
            high = "#B2182B",
            midpoint = 0,
            limits = c(-1, 1),
            na.value = colors$na_fill,
            name = "Spearman rho"
        ) +
        # The size has a lower limit. With scale_size_area a rho of 0.03 would
        # be an invisible point and look like a missing test.
        scale_size(range = c(1.8, 11), limits = c(0, 1), guide = "none") +
        labs(
            title = "Correlation between the clinical variables",
            subtitle = paste(
                "Circle size: strength of the correlation (|rho|). Colour:",
                "direction. Number: rho, shown if p < 0.05 (not adjusted)"
            ),
            x = NULL,
            y = NULL,
            caption = cap_wrap(
                paste0(
                    "If two variables are strongly correlated, their results ",
                    "in the association heatmap are not independent. ",
                    "Variables with two levels are coded 0 and 1; the level ",
                    "named on the axis is 1.",
                    if (length(dropped)) {
                        paste0(
                            " Left out, because they have three or more ",
                            "unordered levels: ",
                            paste(dropped, collapse = ", "),
                            "."
                        )
                    } else {
                        ""
                    }
                ),
                wd
            )
        ) +
        theme_cyto(9, colors = colors) +
        theme(
            axis.text.x = element_text(angle = 30, hjust = 1),
            panel.grid.major = element_line(
                colour = colors$grid_major,
                linewidth = 0.25
            ),
            legend.position = "right",
            legend.justification = "top",
            legend.direction = "vertical",
            plot.caption = element_text(
                size = 7,
                hjust = 0,
                colour = colors$caption_text
            )
        )
    # A fixed size in inches per cell, so the cells are about as wide as they
    # are high for any number of variables.
    safe_ggsave(
        outfile,
        plot = fig,
        width = wd,
        height = cell * nv + 3.6,
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}

#' Populations, samples and clinical variables in one figure
#'
#' One column per sample, ordered by the clinical variable named in `order_by`.
#' The strips at the top show the clinical variables. Below them is one row per
#' population, filled with the z-score of the sample within that population, so
#' that rare and frequent populations can both be read.
#'
#' The figure contains no test. The tests are in `clinical_association.csv`.
#' @param freq population_frequencies table.
#' @param clin named list of clinical variables, sample_id -> value.
#' @param outfile path.
#' @param order_by which clinical variable orders the columns; the first numeric
#'   one by default.
#' @param value_col frequency column.
#' @param max_vars most clinical strips to draw. `Inf` by default, so every
#'   variable passed to `--clinical-columns` appears; the figure grows taller
#'   with each strip rather than dropping the later ones.
#' @param dpi resolution.
#' @param colors palette.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' id <- x$samples$sample_id
#' clin <- list(
#'     age_years = setNames(x$samples$age_years, id),
#'     cohort = x$group_of
#' )
#' out <- tempfile(fileext = ".png")
#' fig_clinical_landscape(x$freq, clin, out, order_by = "age_years", dpi = 100)
#' file.exists(out)
#' @export
fig_clinical_landscape <- function(
    freq,
    clin,
    outfile,
    order_by = NULL,
    value_col = NULL,
    max_vars = Inf,
    dpi = 200,
    colors = fcs_colors()
) {
    if (is.null(freq) || !nrow(freq) || !length(clin)) {
        return(invisible(NULL))
    }
    if (is.null(value_col)) {
        value_col <- abundance_measure(freq)$col
    }
    if (!value_col %in% names(freq)) {
        return(invisible(NULL))
    }
    d <- qc_pass_rows(freq)
    d <- d[!duplicated(d[, c("sample_id", "population")]), , drop = FALSE]
    d <- d[is.finite(d[[value_col]]), , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }

    # Every clinical variable the run was given, not the first six. A cap here
    # dropped whatever was listed last in --clinical-columns without saying so,
    # which on the cohort that found it was all four laboratory values and the
    # microbiology. The strips scale the figure's height, so more variables make
    # it taller rather than squeezing it.
    vars <- utils::head(names(clin), max_vars)
    # The columns are ordered by the design: first the visit, then the study
    # group within it. Ordered by a severity score, the visits would be mixed,
    # and the gradient of the score could be read as a result.
    #
    # order_by takes several variables, applied in turn. Numeric ones are sorted
    # by value, categorical ones by natural_cluster_factor, so d10 follows d7.
    if (is.null(order_by)) {
        order_by <- intersect(c("timepoint", "visit", "day"), names(clin))
    }
    if (!length(order_by) || all(is.na(order_by))) {
        nm <- vars[vapply(
            vars,
            function(v) clin_is_numeric(clin[[v]]),
            logical(1)
        )]
        order_by <- if (length(nm)) nm[1] else character(0)
    }
    order_by <- order_by[!is.na(order_by) & order_by %in% names(clin)]
    # One string for the caption and subtitle. order_by is a VECTOR now, so the
    # `if (!is.na(order_by))` these two used to carry would be a length-0 or
    # length-2 condition, an error either way.
    ord_lab <- if (length(order_by)) {
        paste(order_by, collapse = ", then ")
    } else {
        ""
    }
    ids <- sort(unique(d$sample_id))
    if (length(ids) < 3L) {
        return(invisible(NULL))
    }
    if (length(order_by)) {
        keys <- lapply(order_by, function(v) {
            x <- clin[[v]][ids]
            if (clin_is_numeric(x)) {
                suppressWarnings(as.numeric(as.character(x)))
            } else {
                as.integer(natural_cluster_factor(as.character(x)))
            }
        })
        # A key that is entirely NA would sort every column into one bucket and
        # silently discard the variable; drop it and keep the rest.
        keys <- Filter(function(k) !all(is.na(k)), keys)
        if (length(keys)) {
            ids <- ids[do.call(order, c(keys, list(ids), list(na.last = TRUE)))]
        }
    }
    d$.samp <- factor(d$sample_id, levels = ids)
    d <- d[!is.na(d$.samp), , drop = FALSE]

    # Z within population. A population measured in one sample only has no
    # spread and is dropped rather than drawn as a row of zeros.
    d$.z <- stats::ave(d[[value_col]], d$population, FUN = function(v) {
        s <- stats::sd(v, na.rm = TRUE)
        if (!is.finite(s) || s == 0) {
            rep(NA_real_, length(v))
        } else {
            (v - mean(v, na.rm = TRUE)) / s
        }
    })
    d <- d[is.finite(d$.z), , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }
    # Most abundant population at the top, so the eye starts where the counting
    # uncertainty is smallest.
    ord <- stats::aggregate(
        stats::reformulate("population", value_col),
        d,
        stats::median
    )
    d$.pop <- factor(
        d$population,
        levels = ord$population[order(ord[[value_col]])]
    )

    wd <- max(8, 0.34 * length(ids) + 4.6)
    main <- ggplot(d, aes(.samp, .pop, fill = .z)) +
        geom_tile(colour = colors$tile_border, linewidth = 0.25) +
        scale_fill_gradient2(
            low = "#2166AC",
            mid = "white",
            high = "#B2182B",
            midpoint = 0,
            na.value = colors$na_fill,
            name = "z within population"
        ) +
        scale_x_discrete(drop = FALSE) +
        labs(
            x = NULL,
            y = NULL,
            caption = cap_wrap(
                paste0(
                    "Descriptive, no test. Compare colours within a row, not ",
                    "between rows. The tests are in clinical_association.csv."
                ),
                wd
            )
        ) +
        theme_cyto(8, colors = colors) +
        theme(
            axis.text.x = element_text(angle = 60, hjust = 1, size = 6),
            panel.grid = element_blank(),
            plot.caption = element_text(
                size = 7,
                hjust = 0,
                colour = colors$caption_text
            )
        )

    # ---- one strip per clinical variable, each with its own scale ------------
    # Separate plots rather than extra rows of the matrix: ggplot allows one
    # fill scale per plot, and a severity score and an infection focus cannot
    # share one.
    strip <- function(cv) {
        v <- clin[[cv]][ids]
        s <- data.frame(
            .samp = factor(ids, levels = ids),
            .lab = cv,
            stringsAsFactors = FALSE
        )
        base <- function(p) {
            p +
                labs(x = NULL, y = NULL) +
                scale_x_discrete(drop = FALSE) +
                theme_cyto(8, colors = colors) +
                theme(
                    axis.text = element_blank(),
                    axis.ticks = element_blank(),
                    panel.grid = element_blank(),
                    strip.background = element_rect(
                        fill = colors$grid_major,
                        colour = NA
                    ),
                    strip.text.y.left = element_text(
                        angle = 0,
                        size = 6.5,
                        hjust = 1
                    ),
                    legend.key.size = grid::unit(0.3, "cm"),
                    legend.text = element_text(size = 6),
                    legend.title = element_text(size = 6.5)
                ) +
                facet_grid(rows = vars(.lab), switch = "y")
        }
        if (clin_is_numeric(v)) {
            s$.val <- suppressWarnings(as.numeric(as.character(v)))
            base(
                ggplot(s, aes(.samp, 1, fill = .val)) +
                    geom_tile(colour = colors$tile_border, linewidth = 0.25) +
                    # Trimmed at both ends: magma runs to near-black, and a
                    # black tile for the highest severity score reads as a
                    # missing value, which is what na.value is for.
                    scale_fill_viridis_c(
                        option = "magma",
                        direction = -1,
                        begin = 0.12,
                        end = 0.94,
                        na.value = colors$na_fill,
                        name = cv
                    )
            )
        } else {
            s$.val <- factor(trimws(as.character(v)))
            base(
                ggplot(s, aes(.samp, 1, fill = .val)) +
                    geom_tile(colour = colors$tile_border, linewidth = 0.25) +
                    scale_fill_manual(
                        values = clin_cat_palette(
                            levels(s$.val),
                            colors = colors
                        ),
                        na.value = colors$na_fill,
                        name = cv
                    )
            )
        }
    }
    strips <- lapply(vars, strip)
    npop <- nlevels(d$.pop)
    # The guides are collected on the right, as in every figure of the package.
    # Each strip is a plot of its own, and patchwork then keeps the columns of
    # the strips aligned with the matrix.
    fig <- patchwork::wrap_plots(
        c(strips, list(main)),
        ncol = 1,
        guides = "collect",
        heights = c(rep(0.34, length(strips)), max(2.6, 0.2 * npop))
    ) +
        patchwork::plot_annotation(
            title = "Clinical variables and population abundance per sample",
            subtitle = paste0(
                "One column per sample",
                if (nzchar(ord_lab)) paste0(", ordered by ", ord_lab) else "",
                ". Top: clinical variables. Bottom: population abundance ",
                "as z-scores within each row"
            ),
            theme = theme_cyto(9, colors = colors) +
                theme(
                    legend.position = "right",
                    legend.key.size = grid::unit(0.32, "cm"),
                    legend.text = element_text(size = 6.5),
                    legend.title = element_text(size = 7)
                )
        )
    # The height covers the keys as well as the tiles. The keys are stacked
    # beside the figure, one per variable plus the z-score scale. Estimated
    # height: about an inch for a colour bar, and a fifth of an inch plus one
    # line per category (including NA) for a list. The larger of keys and tiles
    # is used.
    key_in <- vapply(
        vars,
        function(cv) {
            v <- clin[[cv]][ids]
            if (clin_is_numeric(v)) {
                1.05
            } else {
                0.32 +
                    0.14 *
                        (length(unique(trimws(as.character(stats::na.omit(
                            v
                        ))))) +
                            any(is.na(v) | !nzchar(trimws(as.character(v)))))
            }
        },
        numeric(1)
    )
    keys_height <- sum(key_in) + 1.05 + 0.12 * (length(key_in) + 1) + 1.0
    safe_ggsave(
        outfile,
        plot = fig,
        width = wd,
        height = max(0.235 * npop + 0.46 * length(strips) + 3.2, keys_height),
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}

#' Per-patient trajectories across timepoints, split by outcome
#'
#' One line per patient. Box plots per timepoint would hide the direction in
#' which each patient changes: two patients that rise and two that fall look
#' like no change. The figure is descriptive; the test for repeated measures is
#' in `paired_comparison_stats.csv`.
#' @param freq population_frequencies table.
#' @param time_of named vector sample_id -> timepoint.
#' @param patient_of named vector sample_id -> patient.
#' @param outfile path.
#' @param outcome_of optional named vector sample_id -> outcome, used to colour
#'   the lines and to split the mean.
#' @param outcome_name label for the outcome in the key.
#' @param value_col frequency column.
#' @param ncol panels per row.
#' @param time_levels order of the timepoints; sorted unique values by default.
#' @param dpi resolution.
#' @param colors palette.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' # read the eight samples as four patients, each sampled on two days
#' patient_of <- setNames(
#'     rep(c("P1", "P2", "P3", "P4"), each = 2),
#'     x$samples$sample_id
#' )
#' time_of <- setNames(rep(c("d0", "d7"), 4), x$samples$sample_id)
#' out <- tempfile(fileext = ".png")
#' fig_clinical_trajectory(x$freq, time_of, patient_of, out, dpi = 100)
#' file.exists(out)
#' @export
fig_clinical_trajectory <- function(
    freq,
    time_of,
    patient_of,
    outfile,
    outcome_of = NULL,
    outcome_name = "outcome",
    value_col = NULL,
    ncol = 4L,
    time_levels = NULL,
    dpi = 200,
    colors = fcs_colors()
) {
    if (
        is.null(freq) || !nrow(freq) || !length(time_of) || !length(patient_of)
    ) {
        return(invisible(NULL))
    }
    if (is.null(value_col)) {
        value_col <- abundance_measure(freq)$col
    }
    if (!value_col %in% names(freq)) {
        return(invisible(NULL))
    }
    d <- qc_pass_rows(freq)
    d <- d[!duplicated(d[, c("sample_id", "population")]), , drop = FALSE]
    d$.t <- as.character(time_of[d$sample_id])
    d$.pid <- as.character(patient_of[d$sample_id])
    d$.y <- d[[value_col]]
    d <- d[!is.na(d$.t) & !is.na(d$.pid) & is.finite(d$.y), , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }
    tl <- time_levels %||% sort(unique(d$.t))
    d$.t <- factor(d$.t, levels = tl)
    d <- d[!is.na(d$.t), , drop = FALSE]
    # A single timepoint is not a trajectory. Saying so and writing nothing is
    # better than writing a figure of unconnected points called a trajectory.
    if (nlevels(droplevels(d$.t)) < 2L) {
        log_msg("  NOTE trajectory figure skipped: only one timepoint resolved")
        return(invisible(NULL))
    }
    has_out <- !is.null(outcome_of) && length(outcome_of)
    if (has_out) {
        d$.out <- as.character(outcome_of[d$sample_id])
        d$.out[is.na(d$.out)] <- "unknown"
        d$.out <- factor(d$.out, levels = sort(unique(d$.out)))
    } else {
        d$.out <- factor("all samples")
    }
    # The key gives the number of patients, because the thick line is a median
    # and a median of one patient is only that patient. Patients are counted and
    # not samples.
    .npat <- vapply(
        levels(d$.out),
        function(lv) {
            length(unique(d$.pid[d$.out == lv]))
        },
        integer(1)
    )
    .out_lab <- sprintf(
        "%s (%d patient%s)",
        levels(d$.out),
        .npat,
        ifelse(.npat == 1L, "", "s")
    )
    npop <- length(unique(d$population))
    wd <- max(7, 2.4 * min(ncol, npop) + 1.2)

    # The cohort mean per timepoint drawn over the individual lines: the
    # individual lines are the evidence and the mean is the summary, so the
    # summary is the one drawn heavier and on top.
    mn <- stats::aggregate(
        list(.y = d$.y),
        by = list(.t = d$.t, .out = d$.out, population = d$population),
        FUN = stats::median,
        na.rm = TRUE
    )
    fig <- ggplot(d, aes(.t, .y)) +
        geom_line(
            aes(group = interaction(.pid, .out), colour = .out),
            linewidth = 0.35,
            alpha = 0.55
        ) +
        geom_point(aes(colour = .out), size = 1.1, alpha = 0.8) +
        geom_line(
            data = mn,
            aes(group = .out, colour = .out),
            linewidth = 1.15
        ) +
        scale_colour_manual(
            values = clin_cat_palette(levels(d$.out), colors = colors),
            labels = .out_lab,
            name = if (has_out) outcome_name else NULL
        ) +
        facet_wrap(~population, scales = "free_y", ncol = ncol) +
        labs(
            title = "Population abundance per patient and timepoint",
            subtitle = paste0(
                "Thin lines: patients. Thick line: median at each timepoint",
                if (has_out) paste0(" per ", outcome_name) else ""
            ),
            x = NULL,
            y = value_col,
            caption = cap_wrap(
                c(
                    "Descriptive, no test. The paired tests are in",
                    "paired_comparison_stats.csv. Some patients were not sampled at every",
                    "timepoint, so the median can change because the patients differ."
                ),
                wd
            )
        ) +
        theme_cyto(8, colors = colors) +
        theme(
            panel.border = element_rect(
                colour = colors$axis_ticks,
                fill = NA,
                linewidth = 0.4
            ),
            panel.spacing = grid::unit(0.6, "lines"),
            strip.background = element_rect(
                fill = colors$grid_major,
                colour = NA
            ),
            strip.text = element_text(size = 7),
            legend.position = "right",
            legend.justification = "top",
            legend.direction = "vertical",
            plot.caption = element_text(
                size = 7,
                hjust = 0,
                colour = colors$caption_text
            )
        )
    nr <- ceiling(npop / ncol)
    safe_ggsave(
        outfile,
        plot = fig,
        width = wd,
        height = 2.2 * nr + 1.6,
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}

#' Population abundance per batch
#'
#' Shows whether the reported frequencies differ between batches. The other
#' batch diagnostics look at the embedding instead. If a population differs
#' between batches, its difference between groups may come from the acquisition.
#' @param freq population_frequencies table.
#' @param batch_of named vector sample_id -> batch.
#' @param outfile path.
#' @param value_col frequency column.
#' @param ncol panels per row.
#' @param dpi resolution.
#' @param colors palette.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' out <- tempfile(fileext = ".png")
#' fig_populations_by_batch(x$freq, x$batch_of, out, dpi = 100)
#' file.exists(out)
#' @export
fig_populations_by_batch <- function(
    freq,
    batch_of,
    outfile,
    value_col = NULL,
    ncol = 4L,
    dpi = 200,
    colors = fcs_colors()
) {
    if (is.null(freq) || !nrow(freq) || !length(batch_of)) {
        return(invisible(NULL))
    }
    if (is.null(value_col)) {
        value_col <- abundance_measure(freq)$col
    }
    if (!value_col %in% names(freq)) {
        return(invisible(NULL))
    }
    d <- qc_pass_rows(freq)
    d <- d[!duplicated(d[, c("sample_id", "population")]), , drop = FALSE]
    d$batch <- batch_of[d$sample_id]
    d <- d[!is.na(d$batch) & is.finite(d[[value_col]]), , drop = FALSE]
    if (!nrow(d) || length(unique(d$batch)) < 2L) {
        return(invisible(NULL))
    }
    d$.y <- d[[value_col]]
    d$batch <- factor(d$batch, levels = sort(unique(d$batch)))
    npop <- length(unique(d$population))
    nb <- nlevels(d$batch)
    wd <- max(7, 2.2 * min(ncol, npop) + 1.2)

    fig <- ggplot(d, aes(batch, .y, fill = batch)) +
        geom_boxplot(
            outlier.shape = NA,
            linewidth = 0.3,
            colour = colors$bar_outline %||% "grey20"
        ) +
        geom_jitter(
            width = 0.15,
            height = 0,
            size = 1.2,
            alpha = 0.85,
            colour = colors$label_text %||% "grey25"
        ) +
        # A key names the batches, because facet_wrap draws the x-axis labels
        # only on the bottom panel of each column.
        scale_fill_manual(
            values = clin_cat_palette(levels(d$batch), colors = colors),
            name = "Batch"
        ) +
        facet_wrap(~population, scales = "free_y", ncol = ncol) +
        labs(
            title = "Population abundance per batch",
            subtitle = paste0(
                nb,
                " batches, one point per sample. If a population differs ",
                "between batches, a group difference can be a batch effect"
            ),
            x = NULL,
            y = value_col,
            caption = cap_wrap(
                c(
                    "Descriptive, no test. batch_group_confounding.csv shows whether",
                    "batch and study group can be separated."
                ),
                wd
            )
        ) +
        theme_cyto(8, colors = colors) +
        theme(
            panel.border = element_rect(
                colour = colors$axis_ticks,
                fill = NA,
                linewidth = 0.4
            ),
            panel.spacing = grid::unit(0.6, "lines"),
            strip.background = element_rect(
                fill = colors$grid_major,
                colour = NA
            ),
            strip.text = element_text(size = 7),
            legend.position = "right",
            legend.justification = "top",
            legend.direction = "vertical",
            # Past six batches the names overlap when written side by side.
            axis.text.x = if (nb > 6L) {
                element_text(angle = 90, hjust = 1, vjust = 0.5)
            } else {
                element_text()
            },
            plot.caption = element_text(
                size = 7,
                hjust = 0,
                colour = colors$caption_text
            )
        )
    nr <- ceiling(npop / ncol)
    safe_ggsave(
        outfile,
        plot = fig,
        width = wd,
        height = 2.3 * nr + 1.55,
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}
