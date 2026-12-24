# The catalogue of statistical methods
#
# Papers in immunophenotyping report t-tests, ANOVA with Tukey, Mann-Whitney,
# Kruskal-Wallis with Dunn, and the diffcyt methods (edgeR, limma-voom, GLMM).
# `statistical_methods.csv` lists each of them, whether this run computed it,
# and the reason if not.
#
# One test per question is the primary result. Computing several tests and
# choosing the smallest p-value would not be valid.
#
# `normality_tests.csv` holds a Shapiro-Wilk test per population and group and a
# Brown-Forsythe test for equal variances, the two assumptions of a t-test or
# ANOVA. With 4 to 10 values Shapiro-Wilk has almost no power, so a result that
# is not significant is no evidence of normality. The `interpretation` column
# says so.

#' Brown-Forsythe test for equality of variances
#'
#' Levene's test computed on absolute deviations from the group MEDIAN rather
#' than the mean, which is the variant that holds up when the data are skewed,
#' the usual case for population frequencies bounded at zero.
#'
#' @param x Numeric values.
#' @param g Grouping factor.
#' @return list(statistic, p_value, df1, df2), or NULLs when undefined.
#' @keywords internal
brown_forsythe_test <- function(x, g) {
    ok <- is.finite(x) & !is.na(g)
    x <- x[ok]
    g <- factor(g[ok])
    k <- nlevels(g)
    n <- length(x)
    if (k < 2L || n - k < 1L) {
        return(list(
            statistic = NA_real_,
            p_value = NA_real_,
            df1 = NA_integer_,
            df2 = NA_integer_
        ))
    }
    z <- abs(
        x - stats::ave(x, g, FUN = function(v) stats::median(v, na.rm = TRUE))
    )
    zbar <- mean(z)
    zg <- tapply(z, g, mean)
    ng <- tapply(z, g, length)
    num <- sum(ng * (zg - zbar)^2) / (k - 1)
    den <- sum((z - stats::ave(z, g, FUN = mean))^2) / (n - k)
    if (!is.finite(den) || den <= 0) {
        return(list(
            statistic = NA_real_,
            p_value = NA_real_,
            df1 = k - 1L,
            df2 = n - k
        ))
    }
    f <- num / den
    list(
        statistic = f,
        p_value = stats::pf(f, k - 1, n - k, lower.tail = FALSE),
        df1 = k - 1L,
        df2 = n - k
    )
}

#' Normality and equal-variance evidence, per population and group
#'
#' The diagnostics behind cyRAVEN's use of rank tests. One Shapiro-Wilk per
#' population per group, plus one Brown-Forsythe per population across groups.
#'
#' @param freq Long data frame with `sample_id`, `population` and a value
#'   column.
#' @param group_of Named character vector, sample id -> group.
#' @param value_col Column holding the per-sample value.
#' @param transform the scale the parametric tests use, passed to
#'   [parametric_scale()]: the tests here are run on it (column `tested_on`),
#'   so they are evidence about the t-test and ANOVA actually run. Default
#'   `"logit"`, as [parametric_group_tests()].
#' @return data.frame, or NULL when there is nothing testable.
#' @keywords internal
normality_report <- function(
    freq,
    group_of,
    value_col = "pct_of_cd45_pos",
    transform = "logit"
) {
    if (is.null(freq) || !nrow(freq) || !value_col %in% names(freq)) {
        return(NULL)
    }
    d <- freq[is.finite(freq[[value_col]]), , drop = FALSE]
    if ("qc_status" %in% names(d)) {
        d <- d[d$qc_status %in% c("pass", TRUE, "TRUE"), , drop = FALSE]
    }
    d$group <- unname(group_of[d$sample_id])
    d <- d[!is.na(d$group), , drop = FALSE]
    if (!nrow(d)) {
        return(NULL)
    }

    rows <- list()
    # Scale of the parametric tests. parametric_group_tests() uses the logit of
    # the percentages (parametric_scale()), so normality is tested on logits
    # too. Shapiro-Wilk does not depend on the location, so per group this tests
    # the residuals within the group. Median and IQR are on the reported scale.
    absolute <- identical(value_col, "cells_per_ul") ||
        grepl("absolute|per_ml", value_col)
    for (pop in sort(unique(d$population))) {
        dp <- d[d$population == pop, , drop = FALSE]
        .ps <- parametric_scale(
            dp[[value_col]],
            transform,
            absolute,
            count = if (identical(value_col, "pct_of_cd45_pos")) dp$count,
            n_parent = if (identical(value_col, "pct_of_cd45_pos")) {
                dp$n_parent_events
            }
        )
        dp$.t <- .ps$value
        scale_lab <- .ps$label
        for (g in sort(unique(dp$group))) {
            v_raw <- dp[[value_col]][dp$group == g]
            v <- dp$.t[dp$group == g]
            n <- length(v)
            sw_w <- NA_real_
            sw_p <- NA_real_
            # shapiro.test needs 3..5000 values and a non-zero variance.
            if (n >= 3L && n <= 5000L && stats::sd(v) > 0) {
                st <- try(stats::shapiro.test(v), silent = TRUE)
                if (!inherits(st, "try-error")) {
                    sw_w <- unname(st$statistic)
                    sw_p <- st$p.value
                }
            }
            interp <- if (!is.finite(sw_p)) {
                if (n < 3L) "too few donors to test" else "no variance to test"
            } else if (sw_p < 0.05) {
                "departs from normal; a t-test or ANOVA is not supported here"
            } else if (n < 15L) {
                paste0(
                    "not rejected, but Shapiro-Wilk on ",
                    n,
                    " values has little power - this is NOT evidence of ",
                    "normality"
                )
            } else {
                "consistent with normal"
            }
            rows[[length(rows) + 1L]] <- data.frame(
                population = pop,
                group = g,
                n_donors = n,
                median = round(stats::median(v_raw), 6),
                iqr = round(stats::IQR(v_raw), 6),
                tested_on = scale_lab,
                shapiro_w = round(sw_w, 4),
                shapiro_p = signif(sw_p, 4),
                interpretation = interp,
                stringsAsFactors = FALSE
            )
        }
        bf <- brown_forsythe_test(dp$.t, dp$group)
        rows[[length(rows) + 1L]] <- data.frame(
            population = pop,
            group = "(across groups)",
            n_donors = nrow(dp),
            median = NA_real_,
            iqr = NA_real_,
            tested_on = scale_lab,
            shapiro_w = round(bf$statistic, 4),
            shapiro_p = signif(bf$p_value, 4),
            interpretation = if (!is.finite(bf$p_value)) {
                "variance test undefined"
            } else if (bf$p_value < 0.05) {
                "Brown-Forsythe: variances differ between groups; Student's t-test would be invalid"
            } else {
                "Brown-Forsythe: no evidence of unequal variance"
            },
            stringsAsFactors = FALSE
        )
    }
    do.call(rbind, rows)
}

#' The methods catalogue
#'
#' Lists the tests that are commonly reported in immunophenotyping and
#' cytometry, whether this run used them, and why. Written on every run.
#'
#' A method is listed as used only when this run wrote its result, which `ran`
#' records from the files. The parametric tests are written by default beside
#' the rank tests (parametric_tests.csv, posthoc_tests.csv) and are listed as
#' secondary results.
#'
#' @param n_groups Number of group levels compared, or NA.
#' @param paired Whether a paired comparison was written.
#' @param n_tests Number of tests corrected together, or NA.
#' @param ran Named list of logicals saying which analyses wrote output:
#'   `group_tests`, `parametric`, `compositional`, `uncertainty`, `normality`,
#'   `batch`, `confounding`, `rank_ancova`, `edger`, `shared_day`, `mixed`. An
#'   absent entry takes the value a grouped run with the default options has.
#' @return data.frame.
#' @keywords internal
statistical_methods_table <- function(
    n_groups = NA_integer_,
    paired = FALSE,
    n_tests = NA_integer_,
    ran = list()
) {
    used <- function(what, applied, why) {
        data.frame(
            method = what,
            role = "used",
            applied_to = applied,
            rationale = why,
            stringsAsFactors = FALSE
        )
    }
    not <- function(what, why) {
        data.frame(
            method = what,
            role = "not used",
            applied_to = NA_character_,
            rationale = why,
            stringsAsFactors = FALSE
        )
    }

    two <- is.finite(n_groups) && n_groups == 2L
    many <- is.finite(n_groups) && n_groups > 2L
    did <- function(k, default) isTRUE(ran[[k]] %||% default)
    tests <- did("group_tests", two || many)
    parametric <- tests && did("parametric", TRUE)
    no_test <- paste(
        "No between-group test ran in this run: fewer than two",
        "groups, or --no-group-tests."
    )
    no_par <- "--no-parametric was set, so no parametric test was written."

    rows <- list(
        if (tests) {
            used(
                "Wilcoxon rank-sum (Mann-Whitney U)",
                "each group against the reference, per population",
                paste(
                    "Rank based, so it assumes neither normality nor equal",
                    "variance. At 4 to 10 donors per group normality cannot",
                    "be verified, which is why it is the primary test and the",
                    "parametric ones are secondary."
                )
            )
        } else {
            not("Wilcoxon rank-sum (Mann-Whitney U)", no_test)
        },
        if (many && tests) {
            used(
                "Kruskal-Wallis",
                "omnibus across all groups, per population",
                "Asks whether any group differs before the pairwise tests are read."
            )
        } else {
            not(
                "Kruskal-Wallis",
                if (tests) {
                    "Needs three or more groups; this run compares fewer."
                } else {
                    no_test
                }
            )
        },
        if (isTRUE(paired)) {
            used(
                "Wilcoxon signed-rank",
                "paired samples, per population (Friedman across three or more conditions)",
                "The paired counterpart of the rank-sum test."
            )
        } else {
            not(
                "Wilcoxon signed-rank / paired t-test",
                "No paired design was declared. Requires repeated samples per donor."
            )
        },
        if (tests) {
            used(
                "Cliff's delta",
                "reported beside every rank-sum p-value",
                paste(
                    "Effect size. A p-value states how surprising a",
                    "difference is, never how large. Delta is the probability",
                    "a random donor from one group exceeds one from the",
                    "other, minus the reverse."
                )
            )
        } else {
            not("Cliff's delta", no_test)
        },
        used(
            "Benjamini-Hochberg",
            if (is.finite(n_tests)) {
                paste(n_tests, "tests corrected together")
            } else {
                "every test in the family"
            },
            paste(
                "Controls the false discovery rate. Twenty tests at p < 0.05",
                "produce about one false positive by chance alone, so the raw",
                "p-value is not the number to read."
            )
        ),
        if (did("normality", tests)) {
            used(
                "Shapiro-Wilk",
                "per population per group, in normality_tests.csv",
                paste(
                    "The evidence for choosing a rank test. Reported so the",
                    "choice can be checked rather than taken on trust."
                )
            )
        } else {
            not("Shapiro-Wilk", "No grouping, so there were no groups to test.")
        },
        if (did("normality", tests)) {
            used(
                "Brown-Forsythe",
                "per population across groups, in normality_tests.csv",
                paste(
                    "Equality of variances, the second assumption behind a",
                    "t-test or ANOVA. Median-centred, which survives skew."
                )
            )
        } else {
            not(
                "Brown-Forsythe",
                "No grouping, so there were no groups to test."
            )
        },
        if (did("uncertainty", TRUE)) {
            used(
                "Wilson score interval",
                "counting uncertainty on every frequency",
                paste(
                    "Confidence interval for a proportion that stays sensible",
                    "near 0% and 100% and at small counts, where the textbook",
                    "normal approximation does not."
                )
            )
        } else {
            not(
                "Wilson score interval",
                "--no-uncertainty was set, so no counting interval was computed."
            )
        },
        if (did("batch", FALSE)) {
            used(
                "Cramer's V",
                "batch against each design variable, in batch_group_confounding.csv",
                paste(
                    "Association between two categorical variables. Above",
                    "Cohen's large association, batch correction is refused",
                    "rather than attempted."
                )
            )
        } else {
            not("Cramer's V", "No batch diagnostic was written in this run.")
        },
        if (did("batch", FALSE)) {
            used(
                "Permutation null (iLISI)",
                "batch mixing on the embedding",
                "Gives the score expected under no batch structure, by shuffling labels."
            )
        } else {
            not(
                "Permutation null (iLISI)",
                "No batch diagnostic was written in this run."
            )
        },
        if (did("shared_day", FALSE)) {
            used(
                "Van Elteren (stratified Wilcoxon)",
                "each group against the reference on acquisition days holding both, in shared_day_sensitivity.csv",
                paste(
                    "Ranks within each day, weighted by 1/(n + 1), p by",
                    "permuting labels within days. A sensitivity analysis: it",
                    "drops every sample on a day without the other group, and",
                    "min_attainable_p says how small a p the remaining days",
                    "allow."
                )
            )
        } else {
            not(
                "Van Elteren (stratified Wilcoxon)",
                paste(
                    "Not run: no reference group, one acquisition date, or a",
                    "repeated-measures design."
                )
            )
        },
        if (tests && did("compositional", TRUE)) {
            used(
                "Centred log-ratio",
                "compositional re-test of every abundance finding",
                paste(
                    "Frequencies of a whole sum to 100%, so one population",
                    "rising forces others down. The CLR removes that",
                    "constraint."
                )
            )
        } else {
            not(
                "Centred log-ratio",
                if (tests) {
                    "--no-compositional was set, so the CLR re-test was not run."
                } else {
                    no_test
                }
            )
        },

        if (parametric && two) {
            used(
                "Student's t-test",
                "p_student_t in parametric_tests.csv, on logit percentages",
                paste(
                    "Secondary, written because papers report it. Assumes",
                    "normality and equal variances; read it only where",
                    "assumptions_met is TRUE, and the rank test otherwise."
                )
            )
        } else {
            not(
                "Student's t-test",
                if (!tests) {
                    no_test
                } else if (!parametric) {
                    no_par
                } else {
                    "Compares two groups; this run compares more."
                }
            )
        },
        if (parametric && two) {
            used(
                "Welch's t-test",
                "primary_test in parametric_tests.csv, on logit percentages",
                paste(
                    "Secondary. Drops the equal-variance assumption but keeps",
                    "normality, which cannot be verified at these group",
                    "sizes; see residuals_normal."
                )
            )
        } else {
            not(
                "Welch's t-test",
                if (!tests) {
                    no_test
                } else if (!parametric) {
                    no_par
                } else {
                    "Compares two groups; this run compares more."
                }
            )
        },
        if (parametric && many) {
            used(
                "One-way ANOVA with Tukey",
                "p_student_t in parametric_tests.csv; Tukey HSD in posthoc_tests.csv",
                paste(
                    "Secondary. The parametric counterpart of Kruskal-Wallis",
                    "with Dunn; valid where both assumption columns hold."
                )
            )
        } else {
            not(
                "One-way ANOVA with Tukey",
                if (!tests) {
                    no_test
                } else if (!parametric) {
                    no_par
                } else {
                    "Needs three or more groups."
                }
            )
        },
        if (parametric && many) {
            used(
                "Welch's ANOVA with Games-Howell",
                "primary_test in parametric_tests.csv; Games-Howell in posthoc_tests.csv",
                paste(
                    "Secondary. The unequal-variance form of the ANOVA and",
                    "its post-hoc test."
                )
            )
        } else {
            not(
                "Welch's ANOVA with Games-Howell",
                if (!tests) {
                    no_test
                } else if (!parametric) {
                    no_par
                } else {
                    "Needs three or more groups."
                }
            )
        },
        if (parametric && many) {
            used(
                "Dunn's test",
                "pairwise after Kruskal-Wallis, in posthoc_tests.csv",
                paste(
                    "Compares mean ranks computed over all groups, with a tie",
                    "correction, which is the follow-up the omnibus rank test",
                    "calls for."
                )
            )
        } else {
            not(
                "Dunn's test",
                if (!tests) {
                    no_test
                } else if (!parametric) {
                    no_par
                } else {
                    "Needs three or more groups."
                }
            )
        },
        if (did("rank_ancova", FALSE)) {
            used(
                "Rank ANCOVA (Conover-Iman)",
                "group effect adjusted for covariates, in covariate_adjusted_stats.csv",
                paste(
                    "Exploratory, requested with --rank-ancova: a linear",
                    "model on ranks with the covariates as terms, refused",
                    "below the minimum residual degrees of freedom."
                )
            )
        } else {
            NULL
        },
        not(
            "Two-way / repeated-measures ANOVA",
            paste(
                "For factorial or within-donor designs. Covariates are",
                "diagnosed in confounding_diagnostics.csv and adjusted only",
                "on request (--rank-ancova); repeated measures are tested",
                "within donor with --paired-column."
            )
        ),
        if (did("mixed", FALSE)) {
            used(
                "Binomial GLMM (lme4), parametric-bootstrap LRT",
                "exclusive-label counts per population over visits, in mixed_abundance_stats.csv (--mixed-model)",
                paste(
                    "Random intercepts per donor and per sample",
                    "(overdispersion), optionally per acquisition day; every",
                    "sample enters, incomplete donors included. The",
                    "chi-squared likelihood-ratio p rejected 7-18% of null",
                    "data sets at 0.05 on a 13-donor layout, so the p is a",
                    "parametric bootstrap, which rejected 2-5%."
                )
            )
        } else {
            not(
                "Binomial GLMM for repeated measures",
                paste(
                    "Requested with --mixed-model alongside --paired-column",
                    "and --condition-column; uses every sample, incomplete",
                    "donors included."
                )
            )
        },
        if (did("edger", FALSE)) {
            used(
                "edgeR negative binomial GLM (diffcyt-DA-edgeR)",
                "exclusive-label cell counts per population, in edger_abundance_stats.csv (--edger)",
                paste(
                    "A count model with each sample's total as the offset,",
                    "run as diffcyt runs it; secondary to the rank tests on",
                    "percentages, and on a dozen declared populations its",
                    "shared dispersion has little to borrow from."
                )
            )
        } else {
            not(
                "diffcyt: edgeR, limma-voom, GLMM",
                paste(
                    "Cluster-level cytometry methods that borrow strength",
                    "across clusters via an empirical Bayes prior. That prior",
                    "pays off at mass-cytometry marker counts and many",
                    "clusters; on a declared panel of about a dozen",
                    "populations there is little to borrow. The edgeR form is",
                    "available with --edger."
                )
            )
        },
        if (did("confounding", FALSE)) {
            used(
                "Fisher's exact",
                "a categorical covariate against the groups, in confounding_diagnostics.csv",
                paste(
                    "Counts of donors in categories, such as sex by group, at",
                    "cell counts where the chi-squared approximation does not",
                    "hold; p-value simulated."
                )
            )
        } else {
            not(
                "Chi-squared / Fisher's exact",
                paste(
                    "For counts of donors in categories, not for per-donor",
                    "frequencies. No categorical covariate was tested in this",
                    "run."
                )
            )
        },
        not(
            "Pearson correlation",
            "Assumes linearity and normality; Spearman is used where rank correlation is needed."
        ),
        not(
            "Bonferroni",
            paste(
                "Controls the family-wise error rate, which is stricter than",
                "needed for a screen across populations. BH is used instead;",
                "multiply the raw p-value by the test count if Bonferroni is",
                "required by a journal."
            )
        )
    )
    out <- do.call(rbind, Filter(Negate(is.null), rows))
    out$n_groups <- n_groups
    out
}

# Feasibility of the design
#
# Lists what will be tested and what the design allows. It covers two cases that
# the results do not show. A group that is too small is skipped by
# stats_group_comparison() and has no row. If a donor contributes to more than
# one group, as with timepoints, an unpaired test treats repeated measures as
# independent.

#' Report which group comparisons can be made, and which cannot
#'
#' Writes `design_feasibility.csv`: one row per group, carrying the sample and
#' donor counts behind it, whether the pipeline will test it, whether an
#' unpaired test of it is defensible, and the reason when those two disagree.
#'
#' @param group_of Named vector, sample_id to group.
#' @param gcol Name of the column the grouping came from.
#' @param min_n Minimum samples per group required to test.
#' @param reference Reference group, or NULL.
#' @param outdir Output directory.
#' @param donor_of Named vector, sample_id to donor. NULL when unavailable, in
#'   which case the repeated-measures check is not attempted and says so.
#' @param tested FALSE under `--no-group-tests`.
#' @return invisible data.frame, or NULL when there is no grouping to report.
#' @keywords internal
write_design_feasibility <- function(
    group_of,
    gcol,
    min_n,
    reference,
    outdir,
    donor_of = NULL,
    tested = TRUE
) {
    g <- group_of[!is.na(group_of)]
    if (!length(g)) {
        return(invisible(NULL))
    }
    groups <- sort(unique(as.character(g)))
    samples_by <- split(names(g), as.character(g))

    donors_by <- if (!is.null(donor_of)) {
        lapply(samples_by, function(s) {
            d <- donor_of[s]
            unique(d[!is.na(d)])
        })
    } else {
        NULL
    }

    # A donor in more than one group is what makes an unpaired test wrong.
    # Counted over DISTINCT donors per group, so a donor sampled twice inside
    # one group is not mistaken for one spanning two.
    shared <- character(0)
    if (!is.null(donors_by) && length(groups) > 1L) {
        per_group <- lapply(donors_by, unique)
        all_d <- unlist(per_group, use.names = FALSE)
        shared <- unique(all_d[duplicated(all_d)])
    }

    ref <- if (!is.null(reference) && reference %in% groups) {
        reference
    } else {
        groups[1]
    }

    rows <- lapply(groups, function(gg) {
        ns <- length(samples_by[[gg]])
        nd <- if (!is.null(donors_by)) length(donors_by[[gg]]) else NA_integer_
        why <- character(0)
        if (!tested) {
            why <- c(why, "--no-group-tests was set")
        }
        if (ns < min_n) {
            why <- c(
                why,
                sprintf("%d sample(s), below --min-group-n %d", ns, min_n)
            )
        }
        if (length(groups) < 2L) {
            why <- c(why, "only one group present")
        }
        # one value per donor is tested, so donors decide where they are known
        n_values <- if (is.na(nd)) {
            ns
        } else {
            nd + sum(is.na(donor_of[samples_by[[gg]]]))
        }
        will <- tested && n_values >= min_n && length(groups) > 1L

        why_invalid <- character(0)
        if (length(shared)) {
            why_invalid <- c(
                why_invalid,
                sprintf(
                    "%d donor(s) also appear in another group; use --paired-column with --condition-column",
                    length(shared)
                )
            )
        }
        if (!is.na(nd) && nd < min_n) {
            why_invalid <- c(
                why_invalid,
                sprintf(
                    "%d donor(s) behind %d sample(s); the unit of replication is the donor",
                    nd,
                    ns
                )
            )
        }
        if (!is.na(nd) && nd >= min_n && nd < ns) {
            why <- c(
                why,
                sprintf(
                    paste(
                        "%d samples from %d donors: the between-group tests",
                        "use one value per donor (the median of its samples)"
                    ),
                    ns,
                    nd
                )
            )
        }
        valid <- !length(why_invalid) && ns >= min_n && length(groups) > 1L

        data.frame(
            group_column = gcol,
            group = gg,
            n_samples = ns,
            n_donors = nd,
            is_reference = identical(gg, ref),
            will_be_tested = if (will) "yes" else "no",
            valid_unpaired = if (is.na(nd) && !length(shared)) {
                "unknown"
            } else if (valid) {
                "yes"
            } else {
                "no"
            },
            reason = paste(c(why, why_invalid), collapse = "; "),
            stringsAsFactors = FALSE
        )
    })
    out <- do.call(rbind, rows)
    if (is.null(donors_by)) {
        out$reason <- ifelse(
            nzchar(out$reason),
            out$reason,
            "no donor column resolved, repeated measures not checked"
        )
    }

    utils::write.csv(
        out,
        out_file(outdir, "design_feasibility.csv"),
        row.names = FALSE
    )
    log_msg(
        "wrote design_feasibility.csv (",
        nrow(out),
        " group(s) of '",
        gcol,
        "')"
    )

    n_untested <- sum(out$will_be_tested == "no")
    if (n_untested) {
        log_msg(
            "  ",
            n_untested,
            " group(s) will not be tested; the reason is in the table"
        )
    }
    if (length(shared)) {
        log_msg(
            "  WARNING ",
            length(shared),
            " donor(s) appear in more than one '",
            gcol,
            "' group. An unpaired test treats repeated measures on one ",
            "donor as independent samples. Use --paired-column with ",
            "--condition-column for a design like this."
        )
    }
    invisible(out)
}
