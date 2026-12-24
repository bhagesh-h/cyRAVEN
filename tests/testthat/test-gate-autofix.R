# --auto-fix-gates: which gates are skipped
#
# A gate is skipped when its cut has no minimum, or when it keeps far fewer
# cells than the same gate in the other samples. The second rule is needed
# because a gate with a minimum can also be wrong: a viability gate that kept
# 140 of 79,000 cells would reduce every sample of an equalised embedding to
# 140 cells.

test_that("a quantile fallback is skipped: retention is the constant, not the data", {
    r <- gate_needs_autofix(
        "quantile_fallback",
        enabled = TRUE,
        kept = 90,
        parent = 100
    )
    expect_true(r$skip)
    expect_match(r$reason, "quantile fallback")
})

test_that("a valley that keeps almost nothing is skipped whatever its source says", {
    r <- gate_needs_autofix(
        "valley",
        enabled = TRUE,
        kept = 140,
        parent = 79000
    )
    expect_true(r$skip)
    expect_match(r$reason, "0.18%")
    expect_match(r$reason, "misplaced")
})

test_that("a valley with plausible retention is left alone", {
    # 95% live is ordinary for PBMC; 30% is a poor preparation but real.
    expect_false(
        gate_needs_autofix("valley", TRUE, kept = 95, parent = 100)$skip
    )
    expect_false(
        gate_needs_autofix("valley", TRUE, kept = 30, parent = 100)$skip
    )
})

test_that("the floor is far below any plausible value, not near it", {
    # 6% survives, 4% does not: the floor catches broken gates, it does not
    # enforce an expectation about viability.
    expect_false(
        gate_needs_autofix("valley", TRUE, kept = 6, parent = 100)$skip
    )
    expect_true(gate_needs_autofix("valley", TRUE, kept = 4, parent = 100)$skip)
})

test_that("both observations at once are reported as both", {
    r <- gate_needs_autofix("quantile_fallback", TRUE, kept = 1, parent = 100)
    expect_true(r$skip)
    expect_match(r$reason, "AND")
})

test_that("without the flag nothing is skipped, but the reason still explains", {
    r <- gate_needs_autofix(
        "valley",
        enabled = FALSE,
        kept = 140,
        parent = 79000
    )
    expect_false(r$skip)
    expect_match(r$reason, "--auto-fix-gates would skip it")
    # A gate that is fine says nothing at all, so the log stays quiet.
    expect_true(is.na(
        gate_needs_autofix("valley", FALSE, kept = 95, parent = 100)$reason
    ))
})

test_that("missing counts fall back to judging the source alone", {
    # apply_gate_hierarchy always supplies these, but the function must not
    # invent a verdict from NA if a future caller forgets.
    expect_true(gate_needs_autofix("quantile_fallback", TRUE)$skip)
    expect_false(gate_needs_autofix("valley", TRUE)$skip)
    expect_false(gate_needs_autofix("valley", TRUE, kept = 5, parent = 0)$skip)
})

test_that("a peer replacement is written to its own sample's threshold row", {
    # The rows include the declared controls, which the peer pool leaves out; an
    # index built from the pool shifted every row after a control.
    rows <- list(
        data.frame(sample_id = "CTRL", marker = "CD3", threshold = 1),
        data.frame(sample_id = "S1", marker = "CD3", threshold = 2),
        data.frame(sample_id = "S2", marker = "CD3", threshold = 3)
    )
    ix <- thr_row_index(rows)
    expect_equal(unname(ix[paste("S2", "CD3", sep = "\r")]), 3L)
    expect_equal(rows[[ix[[paste("S1", "CD3", sep = "\r")]]]]$sample_id, "S1")
})

test_that("the live share of CD45+ singlets scales a WBC-based concentration", {
    # B4. 1,000 CD45+ singlets of which 800 passed the live gate: 0.8. No live
    # gate: 1.
    n <- 1200L
    cd45 <- c(rep(5, 1000), rep(0, 200))
    live <- c(rep(TRUE, 800), rep(FALSE, 200), rep(TRUE, 200))
    g <- list(
        masks = list(single_cells = rep(TRUE, n), cd45_pos = live & cd45 > 1),
        cd45_x = cd45,
        cd45_threshold = 1,
        viability_threshold = 2
    )
    expect_equal(live_share_of_cd45(g), 0.8)
    g$viability_threshold <- NA_real_
    expect_identical(live_share_of_cd45(g), 1)
})

test_that("a live-cell viability dye can be gated with the dead cells on the dim side", {
    # B5. Living cells bright (calcein-like), 15% dead and dim: with
    # dead_side = "lower" the live gate keeps the bright ones.
    withr::local_seed(3)
    n <- 30000L
    fsc <- 10^stats::rnorm(n, 5, 0.1)
    dead <- stats::runif(n) < 0.15
    dye <- ifelse(dead, stats::rnorm(n, 0, 150), stats::rnorm(n, 8000, 1200))
    ex <- cbind(
        `FSC-A` = fsc,
        `FSC-H` = fsc * 0.9 * stats::rnorm(n, 1, 0.02),
        `SSC-A` = 10^stats::rnorm(n, 4.5, 0.2),
        Calcein = dye,
        CD45 = stats::rnorm(n, 4000, 400)
    )
    rd <- list(
        exprs = ex,
        scatter_cols = c(`FSC-A` = 1L, `FSC-H` = 2L, `SSC-A` = 3L),
        marker_cols = c(Calcein = 4L, CD45 = 5L),
        sample_id = "s"
    )
    g <- suppressMessages(apply_gate_hierarchy(
        rd,
        cofactor = 150,
        viability_name = "Calcein",
        dead_side = "lower"
    ))
    kept <- g$masks$live_cells
    expect_gt(mean(!dead[kept]), 0.97)
    expect_gt(mean(kept[!dead & g$masks$single_cells]), 0.9)
    expect_identical(g$viability_sign, -1)
    expect_message(
        viability_dead_side(NULL, "Calcein"),
        "not a known dead-cell dye"
    )
    expect_identical(
        suppressMessages(viability_dead_side(NULL, "Zombie NIR")),
        "upper"
    )
    expect_error(viability_dead_side("sideways"), "upper' or 'lower")
    for (nm in c(
        "Aqua.Amine.FLR.A",
        "Zombie.Aqua.A",
        "LIVE.DEAD.Blue.A",
        "viability",
        "103-Viability",
        "L/D",
        "LD",
        "Ghost Dye Red 780",
        "FVD eFluor 506",
        "7-AAD"
    )) {
        expect_silent(viability_dead_side(NULL, nm))
    }
    for (nm in c("CD3", "CD45RA", "Gold-labelled CD4")) {
        expect_message(
            viability_dead_side(NULL, nm),
            "not a known dead-cell dye"
        )
    }
})

test_that("a viability FMO sets the live cut where the dead cells make no mode", {
    # O27. A few dim dead cells: no minimum, and the tail gate lies above every
    # event. The FMO's 99.5th percentile is the edge of the unstained cells.
    set.seed(9)
    n <- 30000
    dead <- stats::runif(n) < 0.03
    dye <- ifelse(dead, stats::rnorm(n, 1.9, 0.25), stats::rnorm(n, 0.6, 0.4))
    ex <- cbind(
        `FSC-A` = stats::rnorm(n, 80000, 8000),
        `FSC-H` = 0,
        `SSC-A` = stats::rnorm(n, 30000, 3000),
        Zombie = 150 * sinh(dye)
    )
    ex[, "FSC-H"] <- ex[, "FSC-A"] * stats::rnorm(n, 0.8, 0.01)
    rd <- list(
        exprs = ex,
        scatter_cols = c(`FSC-A` = 1L, `FSC-H` = 2L, `SSC-A` = 3L),
        marker_cols = c(Zombie = 4L),
        sample_id = "s"
    )
    fmo <- 150 * sinh(stats::rnorm(20000, 0.6, 0.4))
    g0 <- suppressMessages(suppressWarnings(
        apply_gate_hierarchy(rd, cofactor = 150, viability_name = "Zombie")
    ))
    g1 <- suppressMessages(suppressWarnings(
        apply_gate_hierarchy(
            rd,
            cofactor = 150,
            viability_name = "Zombie",
            viability_fmo = fmo
        )
    ))
    expect_identical(g1$viability_source, "fmo_q995")
    expect_lt(g1$viability_threshold, g0$viability_threshold)
    expect_gt(mean(!g1$masks$live_cells[dead & g1$masks$single_cells]), 0.5)
})

test_that("the live gate takes the first minimum above the live cells", {
    # O2. Live, damaged (dim) and dead (bright) modes, the dim/bright valley the
    # deeper one. Damaged cells must not be called live.
    set.seed(7)
    n <- 80000
    state <- sample(c("live", "dim", "dead"), n, TRUE, c(0.68, 0.17, 0.15))
    # Dim mode close to the live one: the live/dim valley is shallow (about 0.2
    # relative depth), as it is on the open ICS data this was found on.
    dye <- ifelse(
        state == "live",
        stats::rnorm(n, 0.75, 0.27),
        ifelse(
            state == "dim",
            stats::rnorm(n, 1.75, 0.3),
            stats::rnorm(n, 3.3, 0.2)
        )
    )
    ex <- cbind(
        `FSC-A` = stats::rnorm(n, 80000, 8000),
        `FSC-H` = 0,
        `SSC-A` = stats::rnorm(n, 30000, 3000),
        Aqua = 150 * sinh(dye)
    )
    ex[, "FSC-H"] <- ex[, "FSC-A"] * stats::rnorm(n, 0.8, 0.01)
    rd <- list(
        exprs = ex,
        scatter_cols = c(`FSC-A` = 1L, `FSC-H` = 2L, `SSC-A` = 3L),
        marker_cols = c(Aqua = 4L),
        sample_id = "s"
    )
    g <- suppressMessages(suppressWarnings(
        apply_gate_hierarchy(rd, cofactor = 150, viability_name = "Aqua")
    ))
    kept <- g$masks$live_cells
    expect_identical(g$viability_source, "valley")
    r <- density_valley(
        g$viability_x[g$masks$single_cells],
        floor = g$viability_floor,
        prefer = "lowest",
        details = TRUE,
        min_rel_depth = 0.01
    )
    expect_lt(r$rel_depth, 0.30)
    expect_gt(r$cut, 1.0)
    expect_lt(r$cut, 1.6)
    expect_gt(g$viability_threshold, 1.0)
    expect_lt(g$viability_threshold, 1.5)
    expect_gt(mean(state[kept] == "live"), 0.95)
})

test_that("a lineage stain with no positive cells and a borrowed cut is flagged", {
    # X1. Five samples with CD3+ cells, one without; its CD3 cut is a peer
    # median.
    withr::local_seed(4)
    mk <- function(pos, src, thr = 1.5) {
        n <- 2000L
        x <- c(
            stats::rnorm(n * (1 - pos), 0, 0.3),
            stats::rnorm(n * pos, 3, 0.3)
        )
        list(
            P = list(
                tmat = cbind(CD3 = x),
                thresholds = c(CD3 = thr),
                details = list(CD3 = list(source = src))
            ),
            g = list(masks = list(cd45_pos = rep(TRUE, length(x))))
        )
    }
    s <- list(
        a = mk(0.3, "valley_s8"),
        b = mk(0.35, "valley_s8"),
        c = mk(0.25, "valley_s8"),
        d = mk(0.3, "valley_s8"),
        e = mk(0.4, "valley_s8"),
        bad = mk(0.002, "peer_median"),
        dim = mk(0.002, "valley_s8"),
        # A stain that worked, whose tail cut went above its positive cells
        # (as CD16 above the neutrophils on conventional whole blood).
        tail = mk(0.3, "tailgate", thr = 4.5),
        # A failed stain whose own split fell inside the negatives (an
        # Otsu cut at 0.2 where the others sit at 1.5).
        split = mk(0.002, "otsu", thr = 0.2)
    )
    pops <- lapply(s, `[[`, "P")
    gates <- lapply(s, `[[`, "g")
    spec <- list(`T cells` = list(CD3 = "above"))
    r <- lineage_staining_check(pops, gates, spec)
    expect_true(r$suspect_failed_stain[r$sample_id == "bad"])
    # a density minimum: stain worked
    expect_false(r$suspect_failed_stain[r$sample_id == "dim"])
    expect_true(r$cut_low_outlier[r$sample_id == "split"])
    expect_true(r$suspect_failed_stain[r$sample_id == "split"])
    expect_false(any(r$suspect_failed_stain[
        !r$sample_id %in% c("bad", "split")
    ]))
    expect_lt(r$pct_above_cut[r$sample_id == "tail"], 0.1)
    expect_gt(r$pct_above_reference[r$sample_id == "tail"], 20)
    expect_equal(unique(r$reference_cut), 1.5)
    # The reference is taken within a panel; a panel with too few cuts at a
    # density minimum is not judged.
    r2 <- lineage_staining_check(
        pops,
        gates,
        spec,
        panel = c(
            a = "p1",
            b = "p1",
            c = "p1",
            d = "p1",
            e = "p2",
            bad = "p2",
            dim = "p1",
            tail = "p1",
            split = "p2"
        )
    )
    expect_true(all(is.na(r2$reference_cut[
        r2$sample_id %in% c("e", "bad", "split")
    ])))
    expect_false(any(r2$suspect_failed_stain))
})

test_that("an unlabelled remainder with high side scatter is described", {
    # X5.
    n <- 100L
    lab <- c(rep("T cells", 60), rep("Other CD45+", 40))
    ssc <- c(rep(4, 60), rep(4.6, 40))
    pops <- list(s = list(scored = list(labels = lab)))
    gates <- list(
        s = list(
            masks = list(cd45_pos = rep(TRUE, n)),
            scatter_gate = list(ssc_log10 = ssc)
        )
    )
    u <- unlabelled_cells_table(pops, gates)
    expect_equal(u$pct_unlabelled, 40)
    expect_equal(u$ssc_ratio, round(10^0.6, 3))
})

test_that("a scatter gate without a debris minimum is skipped under auto-fix only", {
    withr::local_seed(4)
    ex <- cbind(
        F = 10^stats::rnorm(5000, 5, 0.08),
        S = 10^stats::rnorm(5000, 4.5, 0.15)
    )
    sc <- list(`FSC-A` = 1L, `SSC-A` = 2L)
    expect_warning(g <- derive_scatter_gate(ex, sc), "60th percentile")
    expect_lt(mean(g$mask), 0.41)
    expect_equal(g$fsc_source, "quantile_fallback")
    expect_silent(h <- derive_scatter_gate(ex, sc, autofix = TRUE))
    expect_gt(mean(h$mask), 0.98)
    expect_equal(h$fsc_source, "skipped_autofix")
    expect_equal(h$fsc_not_applied, g$fsc_lo)
    # with debris the minimum is used, flag or not
    d <- rbind(
        ex,
        cbind(10^stats::rnorm(3000, 3.5, 0.2), 10^stats::rnorm(3000, 3, 0.2))
    )
    expect_equal(
        derive_scatter_gate(d, sc, autofix = TRUE),
        derive_scatter_gate(d, sc)
    )
    expect_equal(derive_scatter_gate(d, sc)$fsc_source, "valley")
})

test_that("the percentile stays where the events below it have no CD45", {
    withr::local_seed(5)
    f <- stats::rnorm(5000, 5, 0.3)
    ex <- cbind(F = 10^f, S = 10^stats::rnorm(5000, 4.5, 0.15))
    sc <- list(`FSC-A` = 1L, `SSC-A` = 2L)
    gate <- function(cd45) {
        suppressWarnings(
            derive_scatter_gate(ex, sc, autofix = TRUE, cd45 = cd45)
        )$fsc_source
    }
    small <- f < stats::quantile(f, 0.6)
    expect_equal(
        gate(stats::rnorm(5000, ifelse(small, 0, 5))),
        "quantile_fallback"
    )
    expect_equal(gate(stats::rnorm(5000, 5)), "skipped_no_debris")
    # small cells a little dimmer than large ones are still cells
    expect_equal(
        gate(stats::rnorm(5000, ifelse(small, 4.5, 5))),
        "skipped_no_debris"
    )
})

test_that("without CD45 the lineage markers decide, with or without auto-fix", {
    withr::local_seed(6)
    n <- 6000L
    f <- stats::rnorm(n, 5, 0.3)
    ex <- cbind(F = 10^f, S = 10^stats::rnorm(n, 4.5, 0.15))
    sc <- list(`FSC-A` = 1L, `SSC-A` = 2L)
    small <- f < stats::quantile(f, 0.6)
    # cells on both sides: about two in three CD3+, CD4 and CD8 on the T cells
    t_cell <- stats::runif(n) < ifelse(small, 0.61, 0.69)
    cells <- cbind(
        CD3 = stats::rnorm(n, ifelse(t_cell, 3000, 0), 300),
        CD4 = stats::rnorm(
            n,
            ifelse(t_cell & stats::runif(n) < 0.6, 2000, 0),
            300
        )
    )
    g <- derive_scatter_gate(ex, sc, lineage = cells)
    expect_equal(g$fsc_source, "skipped_no_debris")
    expect_gt(mean(g$mask), 0.98)
    expect_gt(g$debris_test$share, 0.3)
    # debris below the percentile: nothing stained there
    debris <- cbind(
        CD3 = stats::rnorm(n, ifelse(small, 0, 3000), 300),
        CD4 = stats::rnorm(n, ifelse(small, 0, 2000), 300)
    )
    expect_warning(
        h <- derive_scatter_gate(ex, sc, lineage = debris),
        "60th percentile"
    )
    expect_equal(h$fsc_source, "quantile_fallback")
    expect_lt(h$debris_test$share, 0.125)
    # CD45 wins over the lineage markers when both are given
    expect_warning(
        k <- derive_scatter_gate(
            ex,
            sc,
            cd45 = stats::rnorm(n, ifelse(small, 0, 5)),
            lineage = cells
        ),
        "60th percentile"
    )
    expect_equal(k$fsc_source, "quantile_fallback")
})

test_that("CD45+ cells smaller and dimmer than those above a minimum are not debris", {
    withr::local_seed(8)
    n <- 20000L
    # a spleen-like file: the largest 8% above the minimum, the rest below it
    big <- stats::runif(n) < 0.08
    lf <- ifelse(big, stats::rnorm(n, 6.6, 0.08), stats::rnorm(n, 6.0, 0.12))
    pos <- stats::runif(n) < ifelse(big, 0.95, 0.87)
    # CD45 on the analysis scale: the small cells a step dimmer, the negatives
    # near 0
    cd45 <- ifelse(
        pos,
        stats::rnorm(n, ifelse(big, 4.6, 3.6), 0.4),
        stats::rnorm(n, 0.2, 0.4)
    )
    v <- 6.36
    # on ranks alone few of the small cells reach the median of the large ones
    expect_true(scatter_debris_test(lf, v, cd45 = cd45)$debris)
    # on the stained shares they are cells
    d <- scatter_debris_test(lf, v, cd45 = cd45, cd45_on_scale = TRUE)
    expect_false(d$debris)
    expect_identical(d$signal, "CD45+")
    expect_gt(d$share, 0.85)
    # real debris below still is: CD45-negative events
    cd45d <- ifelse(big, cd45, stats::rnorm(n, 0.2, 0.4))
    expect_true(
        scatter_debris_test(lf, v, cd45 = cd45d, cd45_on_scale = TRUE)$debris
    )
    # and so is debris with a fifth of cells among it
    cd45m <- ifelse(
        big | stats::runif(n) < 0.2,
        cd45,
        stats::rnorm(n, 0.2, 0.4)
    )
    expect_true(
        scatter_debris_test(lf, v, cd45 = cd45m, cd45_on_scale = TRUE)$debris
    )
})

test_that("the scatter debris test needs events on both sides and a signal", {
    lf <- c(rep(4, 30), rep(5, 1000))
    expect_true(is.na(
        scatter_debris_test(lf, 4.5, cd45 = stats::rnorm(1030))$debris
    ))
    expect_true(is.na(scatter_debris_test(rep(c(4, 5), 500), 4.5)$debris))
})

test_that("a live share far from the rest of its panel is flagged", {
    expect_identical(live_share_outliers(c(68, 68, 91)), c(FALSE, FALSE, TRUE))
    expect_identical(live_share_outliers(c(68, 91)), c(NA, NA))
    expect_identical(
        live_share_outliers(c(68, 70, NA, 90, 30), c("a", "a", "a", "b", "a")),
        c(FALSE, FALSE, NA, NA, TRUE)
    )
    # spleens at 90% and brains at 66-70% live: flagged only when compared
    # across tissues
    live <- c(90, 90, 90, 90, 70, 65, 66, 66, 67)
    tis <- rep(c("spleen", "brain"), c(4, 5))
    expect_true(any(live_share_outliers(live)))
    expect_false(any(live_share_outliers(live, tissue = tis)))
})

test_that("population frequencies name the cuts no density minimum placed", {
    spec <- list(
        `T cells` = list(CD3 = "above"),
        `CD107a+ T cells` = list(CD3 = "above", CD107a = "above")
    )
    attr(spec, "cut_scope") <- list(
        `T cells` = list(CD3 = NA_character_),
        `CD107a+ T cells` = list(CD3 = NA_character_, CD107a = "T cells")
    )
    freq <- data.frame(
        sample_id = c("a", "a", "b"),
        population = c("T cells", "CD107a+ T cells", "CD107a+ T cells")
    )
    thr <- data.frame(
        sample_id = c("a", "b"),
        marker = "CD3",
        source = c("valley", "tailgate")
    )
    scoped <- data.frame(
        sample_id = c("a", "b"),
        marker = "CD107a",
        within = "T cells",
        source = c("tailgate", "valley")
    )
    expect_identical(
        population_cuts_without_minimum(freq, spec, thr, scoped),
        c("", "CD107a (tailgate)", "CD3 (tailgate)")
    )
    expect_identical(
        population_cuts_without_minimum(freq, spec, thr, NULL),
        c("", "", "CD3 (tailgate)")
    )
})

test_that("lineage-defining markers take the valley next to the negative mode", {
    spec <- resolve_population_parents(list(
        `T cells` = list(CD3 = "above", CD66 = "below"),
        Granulocytes = list(CD3 = "below", CD66 = "above"),
        `CD4 T cells` = list(parent = "T cells", CD4 = "above"),
        `CD16 bright` = list(CD16 = "bright")
    ))
    expect_setequal(lowest_valley_markers(spec), c("CD3", "CD66"))
    # three modes: negative, dim, bright. The deepest valley is the upper one.
    set.seed(3)
    x <- c(rnorm(30000, 0, 0.3), rnorm(9000, 1.3, 0.25), rnorm(20000, 3.8, 0.3))
    deep <- resolve_threshold("CD66", x)
    low <- resolve_threshold("CD66", x, prefer = "lowest", tail_gate = TRUE)
    expect_gt(deep$threshold, 2)
    expect_lt(low$threshold, 1.2)
    expect_identical(low$prefer, "lowest")
})

test_that("a weak bright population of excluded cells does not set the cut", {
    spec <- resolve_population_parents(list(
        Granulocytes = list(CD66 = "above"),
        `NK cells` = list(CD66 = "below", CD16 = "above")
    ))
    set.seed(6)
    x <- rbind(
        # negatives
        cbind(CD66 = rnorm(20000, 0, 0.3), CD16 = abs(rnorm(20000, 0, 0.5))),
        # NK cells
        cbind(CD66 = rnorm(600, 0, 0.3), CD16 = rnorm(600, 2.6, 0.4)),
        cbind(
            CD66 = rnorm(3000, 3.8, 0.3),
            CD16 = c(abs(rnorm(2000, 0, 0.6)), rnorm(1000, 4.6, 0.3))
        )
    ) # granulocytes
    sh <- reference_share_above("CD16", x, list(CD66 = 2), spec, c(3.9, 1.44))
    expect_gt(sh[1], 0.9) # above the high minimum: granulocytes
    expect_lt(sh[2], sh[1])
    expect_null(reference_share_above(
        "CD16",
        x[, "CD16", drop = FALSE],
        list(CD66 = 2),
        spec,
        1
    ))
    # the low-peak search can be switched off
    r <- resolve_threshold(
        "CD16",
        x[, "CD16"],
        prefer = "lowest",
        tail_gate = TRUE,
        low_peak = FALSE
    )
    expect_false(identical(r$source, "valley_low_peak"))
})

test_that("cells the configuration excludes decide between two valleys", {
    spec <- resolve_population_parents(list(
        `T cells` = list(CD3 = "above", CD66 = "below"),
        Granulocytes = list(CD3 = "below", CD66 = "above")
    ))
    set.seed(4)
    mk <- function(cd3, cd66) cbind(CD3 = cd3, CD66 = cd66)
    thr <- list(CD3 = 2)
    # (a) the intermediate CD66 cells are T cells with a raised background:
    # the lower valley lies inside the negatives, the upper one is right
    xa <- rbind(
        mk(rnorm(15000, 3.5, 0.3), rnorm(15000, 1.4, 0.3)), # T cells, CD66 dim
        mk(rnorm(15000, 0, 0.3), rnorm(15000, 0, 0.3)), # other negatives
        mk(rnorm(15000, 0, 0.3), rnorm(15000, 3.8, 0.3))
    ) # granulocytes
    a <- valley_by_reference("CD66", xa, thr, spec, low = 0.8, deep = 2.6)
    expect_identical(a$choice, "deepest")
    expect_equal(a$threshold, 2.6)
    expect_gt(a$ref_above_low, a$other_above_low)
    expect_identical(a$from, "CD3")
    # (b) the intermediate cells are CD3-negative: dim granulocytes, keep the
    # lower valley
    xb <- rbind(
        mk(rnorm(15000, 3.5, 0.3), rnorm(15000, 0, 0.3)),
        mk(rnorm(15000, 0, 0.3), rnorm(15000, 1.4, 0.3)),
        mk(rnorm(15000, 0, 0.3), rnorm(15000, 3.8, 0.3))
    )
    b <- valley_by_reference("CD66", xb, thr, spec, low = 0.8, deep = 2.6)
    expect_identical(b$choice, "lowest")
    expect_equal(b$threshold, 0.8)
    # (c) no reference cells: the deepest valley, as for any other cut
    c0 <- valley_by_reference(
        "CD66",
        xb[, "CD66", drop = FALSE],
        thr,
        spec,
        low = 0.8,
        deep = 2.6
    )
    expect_identical(c0$choice, "deepest")
    expect_identical(c0$n_reference, 0L)
    # the cut from negative_reference_cut() is unchanged by the shared helper
    nr <- negative_reference_cut("CD66", xa, thr, spec)
    expect_identical(nr$from, "CD3")
    expect_equal(nr$n, sum(xa[, "CD3"] > 2))
})

test_that("a tail-gate cut on a channel that receives spreading is named", {
    spec <- list(
        pDC = list(CD123 = "above", CD3 = "below"),
        `T cells` = list(CD3 = "above")
    )
    freq <- data.frame(
        panel = "p1",
        population = c("pDC", "T cells", "pDC"),
        cuts_without_minimum = c(
            "CD123 (tailgate); CD3 (tailgate)",
            "CD3 (tailgate)",
            ""
        )
    )
    rec <- data.frame(
        panel = "p1",
        receiver = c("CD123", "CD3"),
        n_substantial_sources = c(2L, 0L),
        worst_source = c("CD4", "CD16")
    )
    expect_identical(
        population_cuts_on_spread_receivers(freq, spec, rec),
        c("CD123 (above; from CD4)", "", "")
    )
    expect_identical(
        population_cuts_on_spread_receivers(freq, spec, NULL),
        rep("", 3)
    )
    # a marker name with brackets of its own
    f2 <- data.frame(
        panel = "p1",
        population = "pDC",
        cuts_without_minimum = "CD123 (IL3RA) (tailgate)"
    )
    r2 <- data.frame(
        panel = "p1",
        receiver = "CD123 (IL3RA)",
        worst_source = "CD4",
        n_substantial_sources = 2
    )
    s2 <- list(pDC = list(`CD123 (IL3RA)` = "above"))
    expect_identical(
        population_cuts_on_spread_receivers(f2, s2, r2),
        "CD123 (IL3RA) (above; from CD4)"
    )
})

test_that("a marker positive in no sample is named", {
    lst <- data.frame(
        sample_id = rep(c("a", "b", "c"), each = 2),
        marker = rep(c("CD3", "CD34"), 3),
        pct_above_cut = c(0, 0.01, 0, 0.1, 0, 0.6),
        cut_source = c(
            "tailgate",
            "tailgate",
            "tailgate",
            "valley",
            "tailgate",
            "tailgate"
        )
    )
    n <- c(a = 10000, b = 10000, c = 10000)
    # fewer than 20 events above the cut in every sample: CD3 (0) is named,
    # CD34 (1, 10 and 60 events) is not
    r <- markers_positive_nowhere(lst, n_cd45 = n)
    expect_identical(r$marker, "CD3")
    expect_identical(r$sources, "tailgate in 3")
    expect_identical(
        markers_positive_nowhere(lst, controls = "c", n_cd45 = n)$marker,
        c("CD3", "CD34")
    )
    expect_equal(
        nrow(markers_positive_nowhere(lst[lst$marker == "CD34", ], n_cd45 = n)),
        0L
    )
    # a rare population that is there (0.3% of 10,000 CD45+ cells, 30 events) is
    # not named
    rare <- data.frame(
        sample_id = c("a", "b"),
        marker = "GL7",
        pct_above_cut = c(0.3, 0.3),
        cut_source = "valley"
    )
    expect_equal(nrow(markers_positive_nowhere(rare, n_cd45 = n)), 0L)
    # without counts only a marker with no event above its cut is named
    expect_identical(markers_positive_nowhere(lst)$marker, "CD3")
    # a marker cut only within a parent (a cytokine) is not judged
    expect_equal(
        nrow(markers_positive_nowhere(lst, n_cd45 = n, markers = "CD34")),
        0L
    )
    expect_identical(
        markers_positive_nowhere(
            lst,
            n_cd45 = n,
            markers = c("CD3", "IL2")
        )$marker,
        "CD3"
    )
})

test_that("an FSC-A valley between two groups of cells is not taken as the debris boundary", {
    # O19: lymphocytes (small, CD3+) below a valley, monocytes (large, CD14+)
    # above.
    set.seed(12)
    n1 <- 30000
    n2 <- 3000
    fsc <- c(10^stats::rnorm(n1, 4.9, 0.06), 10^stats::rnorm(n2, 5.4, 0.05))
    # lymphocytes: 75% T cells (CD3+), 20% B cells (CD19+), 5% unstained
    cd3 <- c(
        stats::rnorm(n1 * 0.75, 3, 0.4),
        stats::rnorm(n1 * 0.25, 0, 0.4),
        stats::rnorm(n2, 0, 0.4)
    )
    cd19 <- c(
        stats::rnorm(n1 * 0.75, 0, 0.4),
        stats::rnorm(n1 * 0.20, 3, 0.4),
        stats::rnorm(n1 * 0.05, 0, 0.4),
        stats::rnorm(n2, 0, 0.4)
    )
    cd14 <- c(stats::rnorm(n1, 0, 0.4), stats::rnorm(n2, 3, 0.4))
    lin <- cbind(CD3 = cd3, CD19 = cd19, CD14 = cd14)
    ex <- cbind(`FSC-A` = fsc, `SSC-A` = 10^stats::rnorm(n1 + n2, 4.5, 0.1))
    sc <- c(`FSC-A` = 1L, `SSC-A` = 2L)
    g <- derive_scatter_gate(ex, sc, lineage = lin)
    expect_identical(g$fsc_source, "skipped_no_debris")
    expect_identical(g$fsc_not_applied_source, "valley")
    expect_gt(mean(g$mask), 0.95)
    # real debris below the valley: kept
    deb <- c(10^stats::rnorm(n1, 4.2, 0.08), 10^stats::rnorm(n2 * 4, 4.9, 0.06))
    lin2 <- cbind(
        CD3 = c(stats::rnorm(n1, -0.2, 0.3), stats::rnorm(n2 * 4, 2.5, 0.8)),
        CD14 = c(stats::rnorm(n1, -0.2, 0.3), stats::rnorm(n2 * 4, 0.5, 1))
    )
    ex2 <- cbind(
        `FSC-A` = deb,
        `SSC-A` = 10^stats::rnorm(length(deb), 4.5, 0.1)
    )
    g2 <- derive_scatter_gate(ex2, sc, lineage = lin2)
    expect_identical(g2$fsc_source, "valley")
})

test_that("the scale-outlier check needs four other samples", {
    v <- c(a = 2.5, b = 2.56, c = 1.08, d = 1.2)
    expect_false(any(cut_scale_outliers(v, rep(TRUE, 4))$scale_outlier))
    w <- c(2.5, 2.4, 2.6, 2.55, 2.45, 6)
    so <- cut_scale_outliers(w, rep(TRUE, 6))
    expect_identical(so$scale_outlier, c(rep(FALSE, 5), TRUE))
    expect_identical(so$n_peers[6], 5L)
})

test_that("cuts falling into two groups are named as such", {
    v <- c(
        ID3 = 1.72,
        ID4 = 1.58,
        ID6 = 1.76,
        ID1 = 2.87,
        ID2 = 3.5,
        ID5 = 4.37,
        ID7 = 3.9
    )
    tg <- cut_two_groups(v)
    expect_setequal(tg$low, c("ID3", "ID4", "ID6"))
    expect_gt(tg$gap, 1)
    expect_null(cut_two_groups(c(a = 1, b = 1.2, c = 1.5, d = 1.9)))
    # one sample alone
    expect_null(cut_two_groups(c(a = 1, b = 3, c = 3.1, d = 3.2)))
})

test_that("the populations using a cut are found by scope", {
    spec <- resolve_population_parents(list(
        `T cells` = list(CD3 = "above"),
        `CD4 T cells` = list(parent = "T cells", CD4 = "above"),
        `Naive CD4 T cells` = list(parent = "CD4 T cells", CD45RA = "above"),
        Monocytes = list(CD3 = "below", CD4 = "above")
    ))
    expect_identical(
        populations_using_cut(spec, "CD45RA", "CD4 T cells"),
        "Naive CD4 T cells"
    )
    expect_identical(populations_using_cut(spec, "CD45RA"), character(0))
    expect_identical(populations_using_cut(spec, "CD4"), "Monocytes")
})

test_that("a cofactor at the edge of the search range is named", {
    expect_match(
        cofactor_at_bound(structure(
            5000,
            per_marker = c(a = 5000, b = 4999.99, c = 800)
        )),
        "edge of the range searched"
    )
    expect_match(
        cofactor_at_bound(structure(
            900,
            per_marker = c(a = 5000, b = 4999.99, c = 800)
        )),
        "2 of 3 marker"
    )
    expect_null(cofactor_at_bound(structure(
        150,
        per_marker = c(a = 140, b = 160)
    )))
    # 1.0101, a real cofactor 1% from the lower bound in an open data set, is
    # not at it
    expect_null(cofactor_at_bound(structure(
        900,
        per_marker = c(a = 1.0101, b = 800, c = 900)
    )))
    expect_null(cofactor_at_bound(150))
})

test_that("a weak bright population next to a shoulder gets a minimum, not a tail gate", {
    set.seed(11)
    # negative mode, a long shoulder to about 2.5, and a flat bright population
    # from 3 to 7 holding 2.6% of the events, at 0.7% of the negative mode's
    # height
    x <- c(
        stats::rnorm(60000, 0, 0.35),
        abs(stats::rnorm(15000, 0, 0.8)),
        stats::runif(2000, 3, 7)
    )
    r <- resolve_threshold("CD41", x)
    expect_identical(r$source, "valley_low_peak")
    expect_gt(r$threshold, 2.2)
    expect_lt(r$threshold, 3.3)
    # nothing bright: still a tail gate
    y <- c(stats::rnorm(60000, 0, 0.35), abs(stats::rnorm(15000, 0, 0.8)))
    expect_identical(resolve_threshold("CD41", y)$source, "tailgate")
})

test_that("a CD45 cut above the dominant mode moves to the minimum below it", {
    # O34: thymocytes, CD45+ but dimmer than mature T cells, and a few
    # CD45-negative events; no debris below the scatter cut to measure.
    set.seed(12)
    n <- 40000
    grp <- sample(c("neg", "thy", "mature"), n, TRUE, c(0.015, 0.92, 0.065))
    cd45 <- ifelse(
        grp == "neg",
        stats::rnorm(n, 0.1, 0.25),
        ifelse(
            grp == "thy",
            stats::rnorm(n, 3.5, 0.3),
            stats::rnorm(n, 4.6, 0.2)
        )
    )
    fsc <- c(stats::rnorm(n, 80000, 8000), stats::rnorm(3000, 9000, 2000))
    ex <- cbind(
        `FSC-A` = pmax(fsc, 100),
        `FSC-H` = 0,
        `SSC-A` = c(
            stats::rnorm(n, 30000, 3000),
            stats::rnorm(3000, 6000, 1000)
        ),
        CD45 = 150 * sinh(c(cd45, stats::rnorm(3000, 3.5, 0.3)))
    )
    ex[, "FSC-H"] <- ex[, "FSC-A"] * stats::rnorm(nrow(ex), 0.8, 0.01)
    rd <- list(
        exprs = ex,
        scatter_cols = c(`FSC-A` = 1L, `FSC-H` = 2L, `SSC-A` = 3L),
        marker_cols = c(CD45 = 4L),
        sample_id = "thymus"
    )
    g <- suppressMessages(suppressWarnings(apply_gate_hierarchy(
        rd,
        cofactor = 150
    )))
    expect_lt(g$cd45_threshold, 2.5)
    expect_gt(mean(g$masks$cd45_pos[g$masks$live_cells]), 0.95)
})

test_that("forked workers are capped by memory, never below one", {
    n <- memory_safe_cores(8)
    expect_true(n >= 1L && n <= 8L)
    expect_identical(memory_safe_cores(1), 1L)
    expect_identical(memory_safe_cores(NULL), 1L)
})

test_that("overlapping lineages and unstable cuts are named beside the frequency", {
    freq <- data.frame(
        sample_id = c("b", "b", "l"),
        population = c("T cells", "Microglia", "T cells"),
        count = c(1000, 5000, 800)
    )
    ovl <- data.frame(
        sample_id = "b",
        definition_a = "T cells",
        definition_b = "Microglia",
        kind = "competing",
        cells_matching_both = 600
    )
    po <- population_overlaps(freq, ovl)
    expect_identical(po$text, c("Microglia (60%)", "T cells (12%)", ""))
    expect_equal(po$max_share, c(0.6, 0.12, 0))
    spec <- list(
        `T cells` = list(CD3 = "above"),
        Microglia = list(P2RY12 = "above")
    )
    ut <- data.frame(
        sample_id = c("b", "l"),
        marker = "CD3",
        bootstrap_valley_rate = c(0.55, 0.95)
    )
    expect_identical(
        population_unstable_cuts(freq, spec, ut),
        c("CD3 (found in 55% of resamples)", "", "")
    )
})

test_that("events above the cuts of lineages kept apart are counted per sample", {
    spec <- resolve_population_parents(list(
        `T cells` = list(CD3 = "above", CD19 = "below", CD66 = "below"),
        `CD4 T cells` = list(parent = "T cells", CD4 = "above"),
        `B cells` = list(CD19 = "above", CD3 = "below"),
        Granulocytes = list(CD66 = "above", CD3 = "below", CD19 = "below")
    ))
    pr <- lineages_kept_apart(spec)
    # B cells do not need CD66 below, so CD19 and CD66 are not kept apart
    expect_setequal(paste(pr[, "a"], pr[, "b"]), c("CD19 CD3", "CD3 CD66"))
    # subsets of one lineage are not kept apart
    sub <- resolve_population_parents(list(
        `T cells` = list(CD3 = "above"),
        `CD4 T cells` = list(parent = "T cells", CD4 = "above", CD8 = "below"),
        `CD8 T cells` = list(parent = "T cells", CD8 = "above", CD4 = "below")
    ))
    expect_equal(nrow(lineages_kept_apart(sub)), 0L)
    # markers some population needs together are not kept apart
    mem <- resolve_population_parents(list(
        `naive B cells` = list(CD19 = "above", CD27 = "below", CD3 = "below"),
        `memory B cells` = list(CD19 = "above", CD27 = "above", CD3 = "below"),
        `CD27+ T cells` = list(CD3 = "above", CD27 = "above", CD19 = "below")
    ))
    expect_identical(
        paste(lineages_kept_apart(mem)[, "a"], lineages_kept_apart(mem)[, "b"]),
        "CD19 CD3"
    )
    # a definition that needs one above and leaves the other free holds both
    mono <- resolve_population_parents(list(
        `Classical monocytes` = list(CD3 = "below", CD14 = "above"),
        `HLA-DR low monocytes` = list(
            CD3 = "below",
            CD14 = "above",
            `HLA-DR` = "below"
        ),
        `Non-classical monocytes` = list(
            CD3 = "below",
            CD14 = "below",
            `HLA-DR` = "above"
        ),
        `T cells` = list(CD3 = "above", CD14 = "below")
    ))
    mp <- lineages_kept_apart(mono)
    expect_false(any(paste(mp[, "a"], mp[, "b"]) == "CD14 HLA-DR"))
    expect_true(any(paste(mp[, "a"], mp[, "b"]) == "CD14 CD3"))
    withr::local_seed(7)
    n <- 10000L
    grp <- sample(
        c("T", "B", "G", "TB", "TBG"),
        n,
        TRUE,
        prob = c(0.4, 0.2, 0.35, 0.04, 0.01)
    )
    hi <- function(on) {
        ifelse(on, stats::rnorm(n, 3, 0.3), stats::rnorm(n, 0, 0.3))
    }
    x <- cbind(
        CD3 = hi(grp %in% c("T", "TB", "TBG")),
        CD19 = hi(grp %in% c("B", "TB", "TBG")),
        CD66 = hi(grp %in% c("G", "TBG")),
        CD4 = hi(grp == "T")
    )
    sat <- grp %in% c("TB", "TBG") & stats::runif(n) < 0.5
    pops <- list(
        s1 = list(
            tmat = x,
            thresholds = list(CD3 = 1.5, CD19 = 1.5, CD66 = 1.5, CD4 = 1.5)
        )
    )
    gates <- list(s1 = list(masks = list(cd45_pos = rep(TRUE, n))))
    r <- lineage_conflicts(pops, gates, spec, saturated = list(s1 = sat))
    expect_equal(
        r$pct_two_plus,
        100 * mean(grp %in% c("TB", "TBG")),
        tolerance = 0.2
    )
    expect_equal(r$pct_three_plus, 100 * mean(grp == "TBG"), tolerance = 0.2)
    expect_identical(r$top_pair, "CD19 & CD3")
    expect_equal(r$pct_scatter_saturated, 50, tolerance = 5)
    # without sources no cut counts as measured
    expect_true(is.na(r$pct_two_plus_measured))
    # only pairs whose cuts lie at density minima are judged
    pops$s1$details <- list(
        CD3 = list(source = "valley_s8"),
        CD19 = list(source = "valley_s8"),
        CD66 = list(source = "tailgate")
    )
    r2 <- lineage_conflicts(pops, gates, spec)
    expect_equal(
        r2$pct_two_plus_measured,
        100 * mean(grp %in% c("TB", "TBG")),
        tolerance = 0.2
    )
    expect_identical(r2$cuts_not_measured, "CD66")
    pops$s1$details$CD19$source <- "tailgate"
    expect_true(is.na(
        lineage_conflicts(pops, gates, spec)$pct_two_plus_measured
    ))
    # a configuration without exclusive pairs reports nothing
    expect_null(lineage_conflicts(
        pops,
        gates,
        resolve_population_parents(list(`T cells` = list(CD3 = "above")))
    ))
})

test_that("peers are the samples of the same tissue", {
    # Lung minima at 1.3, spleen minima at 2.5; one spleen sample has no
    # minimum.
    thr <- data.frame(
        sample_id = c(paste0("lung", 1:4), paste0("spleen", 1:4)),
        panel = "p",
        marker = "CD4",
        threshold = c(1.3, 1.25, 1.35, 1.3, 2.5, 2.45, 2.55, 0.4),
        source = c(rep("valley_s4", 7), "tailgate"),
        stringsAsFactors = FALSE
    )
    pooled <- peer_cut_replacements(thr)
    expect_equal(pooled$threshold, stats::median(thr$threshold[1:7]))
    thr$group <- rep(c("lung", "spleen"), each = 4)
    own <- peer_cut_replacements(thr)
    expect_identical(own$sample_id, "spleen4")
    expect_equal(own$threshold, 2.5)
    expect_equal(own$n_peers, 3L)
    # the same rule within a parent
    sr <- transform(thr, within = "T cells", needs_review = FALSE)
    rs <- peer_scoped_replacements(sr)
    expect_equal(rs$threshold, 2.5)
    # a tissue with too few minima of its own takes the panel's
    sr$source[sr$sample_id %in% c("spleen2", "spleen3")] <- "tailgate"
    expect_null(peer_scoped_replacements(sr[sr$group == "spleen", ]))
    rp <- peer_scoped_replacements(sr)
    expect_setequal(rp$sample_id, c("spleen2", "spleen3", "spleen4"))
    expect_equal(
        unique(rp$threshold),
        stats::median(c(1.3, 1.25, 1.35, 1.3, 2.5))
    )
    expect_true(all(grepl("panel's samples", rp$reason)))
    # a tissue of one sample: the panel's cuts are the reference
    one <- data.frame(
        sample_id = c("thymus", paste0("t", 1:5)),
        panel = "p",
        marker = "CD4",
        threshold = c(5, 2.9, 3, 3.1, 2.95, 3.05),
        source = c("tailgate", rep("valley_s4", 5)),
        group = c("thymus", paste0("tissue", 1:5)),
        stringsAsFactors = FALSE
    )
    r1 <- peer_cut_replacements(one)
    expect_identical(r1$sample_id, "thymus")
    expect_equal(r1$threshold, 3)
    expect_match(r1$reason, "too few samples of its tissue \\(thymus\\)")
    # a tissue that can set its own reference keeps it, even when the panel
    # would differ: brains without a minimum, at 0.77 like each other, are not
    # moved to lung minima
    br <- data.frame(
        sample_id = c(paste0("brain", 1:4), paste0("lung", 1:4)),
        panel = "p",
        marker = "CD11c",
        threshold = c(0.76, 0.77, 0.77, 0.76, 2.3, 2.4, 2.35, 2.4),
        source = c(rep("tailgate", 4), rep("valley_s4", 4)),
        group = rep(c("brain", "lung"), each = 4),
        stringsAsFactors = FALSE
    )
    expect_null(peer_cut_replacements(br))
    # without tissues the same brains take the pooled minima
    expect_equal(nrow(peer_cut_replacements(br[, names(br) != "group"])), 4L)
})

test_that("a tail gate above a stained main peak is named, one above a negative peak is not", {
    withr::local_seed(1)
    neg <- rnorm(5000, 0.1, 0.45)
    pos <- c(rnorm(4500, 2.6, 0.5), rnorm(500, 0.1, 0.45))
    expect_lt(main_peak_above_zero(neg)[["sd"]], 1)
    expect_gt(main_peak_above_zero(pos)[["sd"]], 3.5)
    expect_true(all(is.na(main_peak_above_zero(neg, zero = -Inf))))
    thr <- data.frame(
        sample_id = c("a", "b", "c"),
        marker = "CD3",
        source = "tailgate",
        threshold = c(4, 1.6, 1),
        main_peak = c(2.6, 0.1, 2.6),
        main_peak_sd = c(5.2, 0.2, 5.2)
    )
    freq <- data.frame(sample_id = c("a", "b", "c"), population = "T cells")
    expect_identical(
        population_cuts_above_positive_peak(
            freq,
            list(`T cells` = list(CD3 = "above")),
            thr
        ),
        c("CD3 (peak 5.2 SD above zero)", "", "")
    )
})

test_that("a flagged fallback cut within a parent counts as a cut without a minimum", {
    spec <- list(N = list(CD4 = "above", CCR7 = "above"))
    attr(spec, "cut_scope") <- list(
        N = list(CD4 = NA_character_, CCR7 = "CD4 T cells")
    )
    freq <- data.frame(
        sample_id = c("a", "b"),
        population = "N",
        is_control = FALSE,
        qc_status = "pass"
    )
    thr <- data.frame(
        sample_id = c("a", "b"),
        marker = "CD4",
        source = "valley"
    )
    sc <- data.frame(
        sample_id = c("a", "b"),
        marker = "CCR7",
        within = "CD4 T cells",
        source = "cd45_cut_fallback",
        needs_review = c(TRUE, FALSE)
    )
    freq$cuts_without_minimum <- population_cuts_without_minimum(
        freq,
        spec,
        thr,
        sc
    )
    expect_identical(
        freq$cuts_without_minimum,
        c("CCR7 (cd45_cut_fallback)", "")
    )
    g <- annotate_cut_support(
        data.frame(
            population = "N",
            reference_group = "x",
            comparison_group = "y"
        ),
        freq,
        c(a = "x", b = "y")
    )
    expect_equal(c(g$no_minimum_reference, g$no_minimum_comparison), c(1L, 0L))
})
