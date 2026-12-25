# =============================================================================
# The statistics: do they find the planted effect, and refuse the wrong ones?
# =============================================================================

test_that("differential state finds the planted marker shift", {
    res <- suppressMessages(
        stats_marker_state(synth_mfi(), synth_groups(), reference = "HC")
    )
    expect_false(is.null(res))

    m <- res[res$measure == "median_asinh", ]
    hit <- m[
        m$population == "CD4 T cells" &
            m$marker == "CD4" &
            m$comparison_group == "S1",
    ]
    expect_identical(nrow(hit), 1L)

    # The planted shift is +1.5, and delta_median is a DIFFERENCE, not a ratio,
    # median_asinh runs negative, where a ratio is uninterpretable.
    expect_gt(hit$delta_median, 1.0)
    expect_lt(hit$delta_median, 2.0)
    # Complete separation of 6 controls from 5 patients.
    expect_identical(hit$cliffs_delta, 1)

    # A rank test gives the same smallest p value to every fully separated pair,
    # so with 6 against 5 samples several populations share it. The population
    # that was changed must be among them and have the largest effect.
    expect_equal(hit$p_value, min(m$p_value), tolerance = 1e-12)
    expect_identical(
        which.max(abs(m$delta_median)),
        which(
            m$population == "CD4 T cells" &
                m$marker == "CD4" &
                m$comparison_group == "S1"
        )
    )
})

test_that("differential state counts DONORS, not cells", {
    # n counts samples. Each has 500 cells; with cells as n, the reference would
    # have 3000.
    res <- suppressMessages(
        stats_marker_state(synth_mfi(), synth_groups(), reference = "HC")
    )
    expect_lte(max(res$n_reference), 6L)
    expect_lte(max(res$n_comparison), 5L)
    # cells are reported, just not as n
    expect_gt(max(res$cells_reference), 1000)
})

test_that("differential state tests both measures and adjusts within each", {
    res <- suppressMessages(
        stats_marker_state(synth_mfi(), synth_groups(), reference = "HC")
    )
    expect_setequal(unique(res$measure), c("median_asinh", "pct_positive"))
    expect_true(all(res$p_adj_BH >= res$p_value - 1e-12))
    # Adjusting within each measure, not across both: the two are correlated
    # views of the same cells, so pooling them would over-penalise every hit.
    for (m in unique(res$measure)) {
        i <- res$measure == m
        expect_equal(
            res$p_adj_BH[i],
            stats::p.adjust(res$p_value[i], "BH"),
            tolerance = 1e-12
        )
    }
})

test_that("controls and QC failures never reach a test", {
    mfi <- synth_mfi()
    mfi$is_control[mfi$sample_id == "S01"] <- TRUE
    mfi$qc_status[mfi$sample_id == "S02"] <- "failed"
    res <- suppressMessages(stats_marker_state(
        mfi,
        synth_groups(),
        reference = "HC"
    ))
    expect_lte(max(res$n_reference), 4L)
})

test_that("a population too small to summarise is dropped, not down-weighted", {
    mfi <- synth_mfi()
    mfi$n_cells <- 5L
    expect_null(suppressMessages(
        stats_marker_state(mfi, synth_groups(), reference = "HC")
    ))
})

test_that("CLR is a proper compositional transform", {
    fclr <- clr_frequencies(synth_freq())
    expect_true("clr" %in% names(fclr))
    # A centred log-ratio sums to zero within each composition, by construction.
    sums <- tapply(fclr$clr, fclr$sample_id, sum)
    expect_true(all(abs(sums) < 1e-9))
})

test_that("CLR keeps genuinely-absent populations instead of dropping them", {
    # Zeros are common in rare subsets and are kept.
    f0 <- synth_freq()
    f0$pct_of_cd45_pos[f0$population == "NK cells"] <- 0
    z <- clr_frequencies(f0)
    expect_identical(sum(z$population == "NK cells"), 16L)
    expect_true(all(is.finite(z$clr)))
})

test_that("concordance separates real effects from composition artefacts", {
    freq <- synth_freq()
    grp <- synth_groups()
    raw <- stats_group_comparison(freq, grp, reference = "HC")
    cl <- stats_group_comparison(
        clr_frequencies(freq),
        grp,
        reference = "HC",
        value_col = "clr"
    )
    conc <- compositional_concordance(raw, cl)

    expect_identical(nrow(conc), nrow(raw))
    expect_true(all(
        conc$verdict %in%
            c(
                "robust_to_composition",
                "raw_only__possible_composition_artefact",
                "clr_only__was_masked_by_composition",
                "not_significant_either"
            )
    ))
    # The planted CD4 drop is real, so it must survive the transform.
    expect_true(all(
        conc$verdict[conc$population == "CD4 T cells"] ==
            "robust_to_composition"
    ))

    # Only CD4 was changed. The percentages of all other populations therefore
    # move in the opposite direction, while their CLR effects stay much smaller.
    # The estimates are compared and not the p values, which depend on a few
    # ranks with 6 against 5 samples.
    cd4 <- conc[conc$population == "CD4 T cells", ]
    rest <- conc[conc$population != "CD4 T cells", ]
    expect_true(all(cd4$cliffs_delta_raw < 0))
    expect_true(all(rest$cliffs_delta_raw > 0))
    expect_lt(
        mean(abs(rest$cliffs_delta_clr)),
        mean(abs(rest$cliffs_delta_raw))
    )
})

test_that("confounding needs BOTH facts before it cries wolf", {
    cf <- suppressMessages(stats_confounding(
        synth_freq(),
        synth_patients(),
        synth_smap(),
        synth_groups(),
        covariates = c("age", "sex")
    ))
    expect_false(is.null(cf))

    bal <- cf[cf$comparison == "covariate vs cohort" & cf$covariate == "age", ]
    expect_identical(nrow(bal), 1L)
    expect_lt(bal$p_value, 0.05) # age IS unbalanced

    hi <- cf[grepl("^HIGH", cf$confounder_risk), ]
    # A covariate flagged HIGH is both unbalanced and associated.
    expect_true(all(hi$comparison == "covariate vs outcome"))
    expect_true(all(hi$p_value < 0.05))
})

test_that("rank ANCOVA labels itself and refuses when it cannot fit", {
    ra <- suppressMessages(stats_rank_ancova(
        synth_freq(),
        synth_patients(),
        synth_smap(),
        synth_groups()
    ))
    expect_true(all(grepl("EXPLORATORY|NOT FITTED", ra$status)))
    # when no test is made, the reason is given
    nf <- ra[grepl("^NOT FITTED", ra$status), ]
    if (nrow(nf)) expect_true(all(is.na(nf$p_group_adjusted)))
})

test_that("paired analysis counts incomplete pairs rather than hiding them", {
    smap <- synth_smap()
    pair <- stats::setNames(smap$donor, smap$sample_id)
    cond <- stats::setNames(smap$timepoint, smap$sample_id)

    ps <- stats_paired_comparison(synth_freq(), pair, cond)
    expect_false(is.null(ps))
    expect_lte(max(ps$n_pairs), 8L)
    expect_true(all(abs(ps$rank_biserial) <= 1))

    cond["S02"] <- NA # break one pair
    p2 <- stats_paired_comparison(synth_freq(), pair, cond)
    expect_gte(max(p2$n_incomplete_pairs_dropped), 1L)
})

test_that("each paired comparison uses every donor seen at both of its conditions", {
    # 10 donors at d0 and d3, 7 of them also at d7: d3 vs d0 has 10 pairs, d7 vs
    # d0 has 7, and Friedman runs on the 7 donors seen at all three.
    ids <- c(
        sprintf("P%02d_d0", 1:10),
        sprintf("P%02d_d3", 1:10),
        sprintf("P%02d_d7", 1:7)
    )
    withr::local_seed(3)
    freq <- data.frame(
        sample_id = ids,
        population = "T cells",
        pct_of_cd45_pos = stats::runif(length(ids), 10, 40),
        qc_status = "pass",
        stringsAsFactors = FALSE
    )
    pair <- stats::setNames(sub("_d.$", "", ids), ids)
    cond <- stats::setNames(sub("^.*_", "", ids), ids)
    ps <- stats_paired_comparison(freq, pair, cond, reference = "d0")
    expect_identical(ps$n_pairs[ps$comparison_condition == "d3"], 10L)
    expect_identical(ps$n_pairs[ps$comparison_condition == "d7"], 7L)
    expect_identical(
        ps$n_incomplete_pairs_dropped[ps$comparison_condition == "d7"],
        3L
    )
    expect_identical(
        ps$n_incomplete_pairs_dropped[ps$comparison_condition == "d3"],
        0L
    )
    expect_true(all(is.finite(ps$p_omnibus_friedman)))
})

test_that("threshold drift flags the marker whose gate moves, and only that one", {
    td <- stats_threshold_drift(
        synth_thresholds(),
        synth_groups(),
        spec = default_population_spec()
    )
    expect_false(is.null(td))
    cd4 <- td[td$marker == "CD4", ]
    expect_identical(nrow(cd4), 1L)
    expect_match(cd4$drift_flag, "^FLAGGED")
    expect_false(any(grepl("^FLAGGED", td$drift_flag[td$marker != "CD4"])))
    # a group with fewer than min_n samples is left out and named, not every
    # marker skipped
    g2 <- synth_groups()
    g2[names(g2)[1:2]] <- "tiny"
    td2 <- stats_threshold_drift(
        synth_thresholds(),
        g2,
        spec = default_population_spec()
    )
    expect_false(is.null(td2))
    expect_true(all(td2$groups_left_out == "tiny"))
})

test_that("a comparison with too few samples returns NULL, not a fake number", {
    freq <- synth_freq()
    g <- synth_groups()[1:3] # one group, 3 samples
    expect_null(stats_group_comparison(freq[freq$sample_id %in% names(g), ], g))
})

test_that("the paired effect size is the matched-pairs rank-biserial", {
    # Kerby 2014: (R+ - R-) / (R+ + R-) on the ranks of |d|. For d = 1, 2, 3, -4
    # the ranks are 1..4, so (1 + 2 + 3 - 4) / 10 = 0.2; the share of pairs up
    # minus down, which the column held before, would read 0.5.
    expect_equal(matched_rank_biserial(c(1, 2, 3, -4)), 0.2)
    expect_equal(matched_rank_biserial(c(0, 1, 2)), 1)
    expect_true(is.na(matched_rank_biserial(c(0, 0))))
})

test_that("a group effect does not make an unbalanced covariate a confounder", {
    # Two cohorts far apart in age, a real cohort difference in the outcome, and
    # within each cohort no relation to age. Pooled, age tracks the outcome
    # through the cohort alone; within cohorts it does not.
    sid <- sprintf("S%02d", 1:20)
    grp <- rep(c("A", "B"), each = 10)
    age <- c(21:30, 51:60)
    within <- c(5, 1, 9, 3, 7, 2, 10, 4, 8, 6) # unrelated to age order
    y <- c(within, within + 20)
    expect_lt(
        stats::cor.test(age, y, method = "spearman", exact = FALSE)$p.value,
        0.05
    )
    cf <- suppressMessages(stats_confounding(
        data.frame(
            sample_id = sid,
            population = "P",
            pct_of_cd45_pos = y,
            qc_status = "pass"
        ),
        data.frame(patient_id = sid, age = age),
        data.frame(sample_id = sid, patient_id = sid),
        setNames(grp, sid),
        covariates = "age"
    ))
    expect_false(any(grepl("^HIGH", cf$confounder_risk)))
    out <- cf[cf$comparison == "covariate vs outcome", ]
    expect_match(out$test, "within cohort")
    expect_gt(out$p_value, 0.05)

    # A real age effect inside each cohort is still a confounder.
    y2 <- c(age[1:10] + within / 10, age[11:20] + within / 10)
    cf2 <- suppressMessages(stats_confounding(
        data.frame(
            sample_id = sid,
            population = "P",
            pct_of_cd45_pos = y2,
            qc_status = "pass"
        ),
        data.frame(patient_id = sid, age = age),
        data.frame(sample_id = sid, patient_id = sid),
        setNames(grp, sid),
        covariates = "age"
    ))
    expect_true(any(grepl("^HIGH", cf2$confounder_risk)))
})

test_that("a covariate that explains nothing gets p = 1, not a missing row", {
    # anova() leaves Pr(>F) empty when the sums of squares are equal to
    # rounding. Ranks 1..4 split F = {1, 4}, M = {2, 3}: equal means, no sum of
    # squares.
    expect_equal(
        rank_f_within(c(1, 2, 3, 4), c("F", "M", "M", "F"), rep("A", 4)),
        1
    )
})

test_that("clinical marker association is tested within each population", {
    ids <- names(synth_groups())
    # Monocyte HLA-DR rises with severity, T-cell HLA-DR does not: one test per
    # population and marker keeps them apart, where a median over populations
    # would have mixed them.
    n <- length(ids)
    mfi <- do.call(
        rbind,
        lapply(seq_along(ids), function(i) {
            data.frame(
                sample_id = ids[i],
                population = c("CD4 T cells", "Monocytes"),
                marker = "HLA-DR",
                median_asinh = c((i * 7) %% n, i),
                qc_status = "pass",
                stringsAsFactors = FALSE
            )
        })
    )
    clin <- list(severity = stats::setNames(seq_len(n), ids))
    mk <- stats_clinical_association(NULL, mfi, clin)$markers
    expect_setequal(
        mk$population_marker,
        c("CD4 T cells, HLA-DR", "Monocytes, HLA-DR")
    )
    mono <- mk[mk$population == "Monocytes", ]
    expect_equal(mono$marker, "HLA-DR")
    expect_equal(mono$estimate, 1)
    expect_lt(abs(mk$estimate[mk$population == "CD4 T cells"]), 1)
})

test_that("the edgeR count model finds a planted change and not the others", {
    skip_if_not_installed("edgeR")
    # Six samples per group, five exclusive labels; label C doubles in group B.
    withr::local_seed(12)
    sids <- sprintf("S%02d", 1:12)
    grp <- rep(c("A", "B"), each = 6)
    base <- c(A = 4000, B = 2000, C = 300, D = 800, E = 2900)
    rows <- do.call(
        rbind,
        lapply(seq_along(sids), function(i) {
            mu <- base * stats::runif(1, 0.8, 1.2)
            if (grp[i] == "B") {
                mu["C"] <- mu["C"] * 2
            }
            data.frame(
                sample_id = sids[i],
                population = names(mu),
                count = stats::rnbinom(5, mu = mu, size = 30),
                qc_status = "pass",
                is_control = FALSE,
                stringsAsFactors = FALSE
            )
        })
    )
    er <- stats_edger_abundance(rows, setNames(grp, sids), reference = "A")
    expect_setequal(er$population, names(base))
    expect_true(er$significant_BH[er$population == "C"])
    expect_gt(er$logFC[er$population == "C"], 0.7)
    expect_lt(sum(er$significant_BH[er$population != "C"]), 2)
})

test_that("a population's own defining markers are not tested in it", {
    # A2. With the specification given, (population, defining marker) pairs
    # leave the table and its BH family; every other pair is unchanged.
    spec <- resolve_population_parents(list(
        "CD4 T cells" = list(CD3 = "above", CD4 = "above"),
        "B cells" = list(any_of = list(CD19 = "above", CD20 = "above"))
    ))
    without <- suppressMessages(stats_marker_state(
        synth_mfi(),
        synth_groups(),
        reference = "HC"
    ))
    with <- suppressMessages(stats_marker_state(
        synth_mfi(),
        synth_groups(),
        reference = "HC",
        spec = spec
    ))
    key <- function(d) {
        paste(d$population, d$marker, d$measure, d$comparison_group)
    }
    gone <- setdiff(key(without), key(with))
    expect_true(all(
        sub(" (median_asinh|pct_positive) .*$", "", gone) %in%
            c(
                "CD4 T cells CD3",
                "CD4 T cells CD4",
                "B cells CD19",
                "B cells CD20"
            )
    ))
    expect_false(any(
        with$population == "CD4 T cells" & with$marker %in% c("CD3", "CD4")
    ))
    expect_true(any(with$population != "CD4 T cells" & with$marker == "CD4"))
    kept <- merge(
        without,
        with,
        by = c("population", "marker", "measure", "comparison_group")
    )
    expect_equal(kept$p_value.x, kept$p_value.y)
})

test_that("a zero share is replaced at its own sample's detection limit", {
    # A6. Delta = 0.65 x one event over the sample's parent count, so a small
    # sample's zeros are not set by a large sample's rarest label.
    f <- data.frame(
        sample_id = rep(c("small", "large"), each = 3),
        population = rep(c("A", "B", "C"), 2),
        pct_of_cd45_pos = c(60, 40, 0, 59.999, 40, 0.001),
        n_parent_events = rep(c(3000L, 250000L), each = 3),
        stringsAsFactors = FALSE
    )
    z <- clr_frequencies(f)
    zs <- z[z$sample_id == "small", ]
    # the replaced zero, rebuilt from the CLR: exp(clr) is proportional to the
    # part
    parts <- exp(zs$clr) / sum(exp(zs$clr)) * 100
    expect_equal(
        parts[zs$population == "C"],
        0.65 * 100 / 3000,
        tolerance = 1e-6
    )
    # without the column, the old table-wide rule applies
    z2 <- clr_frequencies(f[, -4])
    p2 <- exp(z2$clr[z2$sample_id == "small"])
    p2 <- p2 / sum(p2) * 100
    expect_equal(p2[3], 0.65 * 0.001, tolerance = 1e-6)
})

test_that("normality is judged on the scale the parametric tests use", {
    # A10. Percentages that are log-normal-ish are skewed on the raw scale and
    # symmetric on the logit; the report tests the logit, as the t-test does.
    set.seed(4)
    ids <- paste0("s", 1:24)
    p <- 100 * plogis(stats::rnorm(24, -3, 1))
    freq <- data.frame(
        sample_id = ids,
        population = "A",
        pct_of_cd45_pos = p,
        stringsAsFactors = FALSE
    )
    g <- setNames(rep(c("x", "y"), 12), ids)
    nt <- normality_report(freq, g)
    expect_true(all(nt$tested_on == "logit"))
    one <- nt[nt$group == "x", ]
    expect_equal(
        one$shapiro_p,
        signif(stats::shapiro.test(logit_pct(p)[g == "x"])$p.value, 4)
    )
    expect_equal(one$median, round(stats::median(p[g == "x"]), 6))
})

test_that("every rank-sum row carries an interval on Cliff's delta", {
    # C1. The planted CD4 shift's interval excludes zero; a null population's
    # covers it; an arm under four values gets none.
    res <- suppressMessages(stats_group_comparison(
        synth_freq(),
        synth_groups(),
        reference = "HC"
    ))
    expect_true(all(
        c("cliffs_delta_ci_low", "cliffs_delta_ci_high") %in% names(res)
    ))
    ok <- is.finite(res$cliffs_delta_ci_low)
    expect_true(all(
        res$cliffs_delta_ci_low[ok] <= res$cliffs_delta[ok] + 1e-9 &
            res$cliffs_delta[ok] <= res$cliffs_delta_ci_high[ok] + 1e-9
    ))
    cd4 <- res[res$population == "CD4 T cells", ]
    expect_true(all(cd4$cliffs_delta_ci_high < 0 | cd4$cliffs_delta_ci_low > 0))
    expect_identical(cliff_delta_ci(1:3, 4:9), c(NA_real_, NA_real_))
    set.seed(5)
    xa <- stats::rnorm(6)
    xb <- stats::rnorm(6)
    before <- .Random.seed
    invisible(cliff_delta_ci(xa, xb))
    expect_identical(.Random.seed, before)
})

test_that("positivity judged against a blind cut is not tested", {
    # C2. Rows whose cut was a fallback are dropped from the pct_positive tests.
    m <- synth_mfi()
    m$cut_source <- ifelse(
        m$population == "B cells",
        "quantile_fallback",
        "valley_s8"
    )
    res <- suppressMessages(stats_marker_state(
        m,
        synth_groups(),
        reference = "HC"
    ))
    expect_false(any(
        res$population == "B cells" & res$measure == "pct_positive"
    ))
    expect_true(any(
        res$population == "B cells" & res$measure == "median_asinh"
    ))
})

test_that("the parametric logit uses each sample's own counts when it has them", {
    # M6. Empirical logit log((k + 0.5) / (n - k + 0.5)); a zero in a small
    # sample and a zero in a large one are no longer given the same value.
    ps <- parametric_scale(
        c(0, 0, 50),
        count = c(0, 0, 500),
        n_parent = c(3000, 250000, 1000)
    )
    expect_identical(ps$label, "empirical logit")
    expect_equal(
        ps$value,
        log((c(0, 0, 500) + 0.5) / (c(3000, 250000, 1000) - c(0, 0, 500) + 0.5))
    )
    expect_gt(ps$value[1], ps$value[2])
    expect_identical(parametric_scale(c(0, 10, 50))$label, "logit")
})

test_that("edgeR offers a QL F test, TMM, a donor block and a parent offset", {
    # M3, M4.
    skip_if_not_installed("edgeR")
    withr::local_seed(12)
    donors <- sprintf("D%d", 1:6)
    sids <- c(paste0(donors, "_a"), paste0(donors, "_b"))
    grp <- rep(c("A", "B"), each = 6)
    base <- c(A = 4000, B = 2000, C = 300, D = 800, E = 2900)
    dfx <- stats::setNames(stats::runif(6, 0.6, 1.6), donors)
    rows <- do.call(
        rbind,
        lapply(seq_along(sids), function(i) {
            mu <- base * dfx[[sub("_.*", "", sids[i])]]
            if (grp[i] == "B") {
                mu["C"] <- mu["C"] * 2
            }
            data.frame(
                sample_id = sids[i],
                population = names(mu),
                count = stats::rnbinom(5, mu = mu, size = 30),
                qc_status = "pass",
                is_control = FALSE,
                stringsAsFactors = FALSE
            )
        })
    )
    g <- setNames(grp, sids)
    blk <- setNames(sub("_.*", "", sids), sids)
    ql <- stats_edger_abundance(rows, g, reference = "A", test = "ql")
    expect_match(ql$test[1], "quasi-likelihood")
    expect_true(all(is.finite(ql$F)))
    bl <- stats_edger_abundance(rows, g, reference = "A", block = blk)
    expect_match(bl$test[1], "donor-blocked")
    expect_true(bl$significant_BH[bl$population == "C"])
    tmm <- stats_edger_abundance(rows, g, reference = "A", norm = "TMM")
    expect_match(tmm$test[1], "TMM")
    # a parent offset: C tested as a share of A
    P <- stats::xtabs(count ~ population + sample_id, data = rows)
    P <- matrix(as.numeric(P), nrow(P), dimnames = dimnames(P))
    off <- P
    off[] <- rep(P["A", ], each = nrow(P))
    po <- stats_edger_abundance(rows, g, reference = "A", offset_counts = off)
    expect_match(po$test[1], "parent-count offset")
    expect_gt(po$logFC[po$population == "C"], 0.5)
    # a population whose parent is missing in one sample is left out, not the
    # test
    off2 <- off
    off2["B", 1] <- NA
    po2 <- suppressMessages(stats_edger_abundance(
        rows,
        g,
        reference = "A",
        offset_counts = off2
    ))
    expect_false(is.null(po2))
    expect_false("B" %in% po2$population)
    expect_true("C" %in% po2$population)
})

test_that("the limma marker-state test finds a planted shift that rank tests cannot at n = 3", {
    # M5. Three samples per group: the exact rank-sum floor is 0.10, while the
    # moderated t borrows variance across features.
    skip_if_not_installed("limma")
    withr::local_seed(2)
    sids <- sprintf("s%d", 1:6)
    g <- setNames(rep(c("A", "B"), each = 3), sids)
    feats <- expand.grid(
        population = sprintf("P%d", 1:8),
        marker = sprintf("M%d", 1:6),
        stringsAsFactors = FALSE
    )
    mfi <- do.call(
        rbind,
        lapply(sids, function(s) {
            data.frame(
                sample_id = s,
                feats,
                n_cells = 500L,
                qc_status = "pass",
                is_control = FALSE,
                median_asinh = stats::rnorm(nrow(feats), 2, 0.1) +
                    ifelse(
                        g[[s]] == "B" &
                            feats$population == "P1" &
                            feats$marker == "M1",
                        1,
                        0
                    )
            )
        })
    )
    res <- stats_marker_state_limma(mfi, g, reference = "A")
    hit <- res[res$population == "P1" & res$marker == "M1", ]
    expect_true(hit$significant_BH)
    expect_lt(hit$p_value, 0.01)
    expect_true(is.finite(hit$p_adj_BB))
    # two-stage adjustment: NA outside selected families
    expect_true(all(is.na(benjamini_bogomolov(
        c(0.5, 0.6, 0.7),
        c("x", "x", "y")
    ))))
    expect_equal(benjamini_bogomolov(c(0.001, 0.5), c("x", "y"))[1], 0.002)
})

test_that("only fixed-quantile positivity cuts are left out of the marker-state tests", {
    # C2 with X4: tail-rule cuts are flagged for review but still measured.
    m <- synth_mfi()
    m$cut_source <- ifelse(
        m$population == "B cells",
        "quantile_fallback",
        ifelse(m$population == "NK cells", "tailgate", "valley_s8")
    )
    res <- suppressMessages(stats_marker_state(
        m,
        synth_groups(),
        reference = "HC"
    ))
    expect_false(any(
        res$population == "B cells" & res$measure == "pct_positive"
    ))
    expect_true(any(
        res$population == "NK cells" & res$measure == "pct_positive"
    ))
})

test_that("nested denominators use the declared parent, else the CD45+ count", {
    fq <- data.frame(
        sample_id = rep(c("s1", "s2"), each = 3),
        population = rep(
            c("CD4 T cells", "Regulatory T cells", "Other CD45+"),
            2
        ),
        count = c(400, 20, 50, 300, 30, 60),
        n_parent_events = rep(c(1000, 900), each = 3),
        stringsAsFactors = FALSE
    )
    par <- c(
        "CD4 T cells" = NA_character_,
        "Regulatory T cells" = "CD4 T cells"
    )
    # Other CD45+ is named by no `parent:`; looking it up must not stop the test
    expect_equal(
        nested_parent_denominators(fq, par),
        c(1000, 400, 1000, 900, 300, 900)
    )
    # no `parent:` anywhere: every population against its CD45+ count
    expect_equal(
        nested_parent_denominators(fq, NULL),
        rep(c(1000, 900), each = 3)
    )
})

rep_freq <- function() {
    data.frame(
        sample_id = c("a1", "a2", "b1", "c1", "d1", "e1", "f1"),
        panel = "p1",
        population = "X",
        pct_of_cd45_pos = c(10, 20, 30, 40, 5, 6, 7),
        count = 1:7,
        n_parent_events = 100L,
        is_control = FALSE,
        qc_status = "pass",
        stringsAsFactors = FALSE
    )
}
rep_group <- stats::setNames(
    rep(c("ref", "case"), c(4, 3)),
    rep_freq()$sample_id
)
rep_donor <- stats::setNames(
    c("A", "A", "B", "C", "D", "E", "F"),
    rep_freq()$sample_id
)

test_that("repeated samples of a donor in one group become one value", {
    r <- donor_level(rep_freq(), rep_group, rep_donor)
    expect_equal(nrow(r), 6L)
    a <- r[r$sample_id == "a1", ]
    expect_equal(
        c(a$pct_of_cd45_pos, a$count, a$n_parent_events, a$n_samples),
        c(15, 3, 200, 2)
    )
    s <- stats_group_comparison(r, rep_group, reference = "ref")
    expect_equal(c(s$n_reference, s$n_samples_reference), c(3L, 4L))
    expect_equal(c(s$n_comparison, s$n_samples_comparison), c(3L, 3L))
})

test_that("a table without repeated donors is returned as it is", {
    d <- rep_freq()
    expect_identical(donor_level(d, rep_group, NULL), d)
    expect_identical(
        donor_level(d, rep_group, stats::setNames(d$sample_id, d$sample_id)),
        d
    )
    # the same donor in two groups is a paired design, not a repeat in a group
    two <- rep_donor
    two[c("a1", "a2", "d1")] <- c("A", "G", "A")
    expect_identical(donor_level(d, rep_group, two), d)
    # two panels of one donor, and samples without a donor
    d$panel[2] <- "p2"
    expect_identical(donor_level(d, rep_group, rep_donor), d)
    expect_identical(
        donor_level(rep_freq(), rep_group, replace(rep_donor, 1:2, NA)),
        rep_freq()
    )
})

test_that("repeated donors do not raise the false-positive rate", {
    withr::local_seed(4)
    id <- paste0("s", 1:42)
    g <- stats::setNames(rep(c("a", "b"), each = 21), id)
    dn <- stats::setNames(rep(paste0("d", 1:6), each = 7), id)
    one <- function() {
        d <- data.frame(
            sample_id = id,
            population = "X",
            is_control = FALSE,
            qc_status = "pass",
            pct_of_cd45_pos = 50 + rep(rnorm(6, 0, 2), each = 7) + rnorm(42)
        )
        c(
            stats_group_comparison(d, g)$p_value,
            stats_group_comparison(donor_level(d, g, dn), g)$p_value
        )
    }
    p <- replicate(40, one())
    expect_gt(mean(p[1, ] < 0.05), 0.2)
    expect_equal(mean(p[2, ] < 0.05), 0) # 3 against 3 cannot reach 0.05
})
