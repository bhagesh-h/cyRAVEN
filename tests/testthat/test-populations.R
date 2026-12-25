test_that("positivity inside a population uses the population's own negative edge", {
    # B1. T cells: negative around 0, a dim activated tail around 1.2. Over all
    # CD45+ cells the HLA-DR cut sits between that and the bright monocytes
    # (around 2.2), which calls almost no T cell positive.
    set.seed(8)
    t_cells <- c(stats::rnorm(4000, 0, 0.25), stats::rnorm(600, 1.2, 0.2))
    res <- function(x) {
        resolve_threshold("HLA-DR", x, adaptive = TRUE, floor = 0)
    }
    w <- within_population_cut(t_cells, cd45_cut = 2.2, resolve = res)
    expect_identical(w$scope, "within population")
    expect_lt(w$threshold, 1.2)
    expect_gt(mean(t_cells > w$threshold), 0.08)
    expect_lt(mean(t_cells > 2.2), 0.01)
    # a defining marker and a small population keep the CD45+ cut
    expect_identical(
        within_population_cut(
            t_cells,
            2.2,
            defining = TRUE,
            resolve = res
        )$threshold,
        2.2
    )
    expect_match(
        within_population_cut(t_cells[1:100], 2.2, resolve = res)$scope,
        "fewer than 200"
    )
})

test_that("a population that is mostly positive keeps the CD45+ cut", {
    # CD127 on CD4 T cells: one mode, positive, no negative cells. The tail cut
    # above that mode called 0% of them positive.
    set.seed(8)
    x <- stats::rnorm(4000, 1.2, 0.4)
    res <- function(z) resolve_threshold("CD127", z, adaptive = TRUE, floor = 0)
    expect_gt(res(x)$threshold, stats::median(x))
    w <- within_population_cut(x, cd45_cut = 0.8, resolve = res)
    expect_identical(w$threshold, 0.8)
    expect_match(w$scope, "most of the population is positive")
    # the same cells below the CD45+ cut are a negative mode: own tail cut
    w <- within_population_cut(x, cd45_cut = 2.5, resolve = res)
    expect_identical(w$scope, "within population")
    # a cut under the main mode (tail: lower) already reads it as positive
    low <- function(z) resolve_threshold("CD127", z, tail = "lower", floor = 0)
    if (low(x)$threshold < stats::median(x)) {
        expect_identical(
            within_population_cut(x, 0.8, resolve = low)$scope,
            "within population"
        )
    }
})

test_that("the positivity cut records its rule and review flag", {
    # C2.
    set.seed(8)
    x <- c(stats::rnorm(4000, 0, 0.25), stats::rnorm(600, 1.2, 0.2))
    res <- function(z) {
        resolve_threshold("HLA-DR", z, adaptive = TRUE, floor = 0)
    }
    w <- within_population_cut(x, 2.2, resolve = res)
    expect_true(is.character(w$source) && nzchar(w$source))
    expect_false(w$needs_review)
    f <- within_population_cut(
        x[1:50],
        2.2,
        resolve = res,
        cd45_detail = list(source = "quantile_fallback", needs_review = TRUE)
    )
    expect_identical(f$source, "quantile_fallback")
    expect_true(f$needs_review)
})

test_that("a quiet re-score does not repeat the unavailable-populations line", {
    # S6.
    tm <- cbind(CD3 = c(0, 5, 5))
    spec <- list(
        `T cells` = list(CD3 = "above"),
        `B cells` = list(CD19 = "above")
    )
    expect_silent(score_populations(
        tm,
        c(CD3 = 1),
        rep(TRUE, 3),
        spec,
        quiet = TRUE
    ))
    expect_message(
        score_populations(tm, c(CD3 = 1), rep(TRUE, 3), spec),
        "UNAVAILABLE"
    )
})

test_that("non-nested definitions that share cells are counted, and can be labelled ambiguous", {
    # X3. NK (CD3- CD56+) and NCM (CD3- CD14- CD16+) are not nested; a CD56+
    # CD16+ cell matches both. T cells and CD4 T cells are nested.
    tm <- cbind(
        CD3 = c(0, 0, 5, 5),
        CD56 = c(5, 0, 0, 0),
        CD14 = 0,
        CD16 = c(5, 5, 0, 0),
        CD4 = c(0, 0, 5, 0)
    )
    thr <- c(CD3 = 1, CD56 = 1, CD14 = 1, CD16 = 1, CD4 = 1)
    spec <- resolve_population_parents(list(
        `NK cells` = list(CD3 = "below", CD56 = "above"),
        `Non-classical monocytes` = list(
            CD3 = "below",
            CD14 = "below",
            CD16 = "above"
        ),
        `T cells` = list(CD3 = "above"),
        `CD4 T cells` = list(CD3 = "above", CD4 = "above")
    ))
    sc <- score_populations(tm, thr, rep(TRUE, 4), spec, quiet = TRUE)
    expect_identical(nrow(sc$overlaps), 1L)
    expect_setequal(
        c(sc$overlaps$definition_a, sc$overlaps$definition_b),
        c("NK cells", "Non-classical monocytes")
    )
    expect_identical(sc$overlaps$kind, "competing") # no common ancestor
    expect_identical(sc$labels[1], "Several definitions") # default: ambiguous
    so <- score_populations(
        tm,
        thr,
        rep(TRUE, 4),
        spec,
        quiet = TRUE,
        overlap_rule = "conditions"
    )
    # more conditions wins
    expect_identical(so$labels[1], "Non-classical monocytes")
    sa <- score_populations(
        tm,
        thr,
        rep(TRUE, 4),
        spec,
        quiet = TRUE,
        ambiguous = TRUE,
        overlap_rule = "conditions"
    )
    expect_identical(sa$labels[1], "Several definitions")
    expect_identical(sa$labels[3], "CD4 T cells") # nested: unchanged
})

test_that("subsets of one declared lineage that cut across each other keep the deeper label", {
    # G2. Classical (CD14+ CD16-) and HLA-DR-low (CD14+ HLA-DR-) monocytes both
    # contain Monocytes: a cross-cut, not a competition. NK cells share no
    # declared ancestor with either.
    tm <- cbind(
        CD3 = 0,
        CD14 = c(5, 5, 0),
        CD16 = c(0, 0, 5),
        `HLA-DR` = c(0, 5, 0),
        CD56 = c(5, 0, 5)
    )
    thr <- c(CD3 = 1, CD14 = 1, CD16 = 1, `HLA-DR` = 1, CD56 = 1)
    spec <- resolve_population_parents(list(
        Monocytes = list(CD3 = "below", CD14 = "above"),
        `Classical monocytes` = list(parent = "Monocytes", CD16 = "below"),
        `HLA-DR low monocytes` = list(parent = "Monocytes", `HLA-DR` = "below"),
        `NK cells` = list(CD3 = "below", CD56 = "above")
    ))
    sc <- score_populations(tm, thr, rep(TRUE, 3), spec, quiet = TRUE)
    o <- sc$overlaps
    k <- function(a, b) {
        o$kind[
            (o$definition_a == a & o$definition_b == b) |
                (o$definition_a == b & o$definition_b == a)
        ]
    }
    expect_identical(
        k("Classical monocytes", "HLA-DR low monocytes"),
        "cross_cut"
    )
    expect_identical(o$common_ancestor[o$kind == "cross_cut"], "Monocytes")
    expect_identical(k("NK cells", "Classical monocytes"), "competing")
    # cell 1: classical + HLA-DR low + NK -> two lineages -> ambiguous
    expect_identical(sc$labels[1], "Several definitions")
    # cell 2: classical only (HLA-DR+) -> classical
    expect_identical(sc$labels[2], "Classical monocytes")
    # the old flag still marks cross-cuts too
    sa <- score_populations(
        tm[1, , drop = FALSE],
        thr,
        TRUE,
        spec,
        quiet = TRUE,
        ambiguous = TRUE,
        overlap_rule = "conditions"
    )
    expect_identical(sa$labels, "Several definitions")
})

test_that("label: false keeps a population out of the single label only", {
    tm <- cbind(CD3 = 0, CD14 = 5, CD16 = 0, `HLA-DR` = 0)
    thr <- c(CD3 = 1, CD14 = 1, CD16 = 1, `HLA-DR` = 1)
    spec <- resolve_population_parents(list(
        Monocytes = list(CD3 = "below", CD14 = "above"),
        `Classical monocytes` = list(parent = "Monocytes", CD16 = "below"),
        `HLA-DR low monocytes` = list(
            parent = "Monocytes",
            `HLA-DR` = "below",
            `CD16` = "below",
            label = FALSE
        )
    ))
    expect_identical(attr(spec, "no_label"), "HLA-DR low monocytes")
    expect_false("label" %in% names(spec[["HLA-DR low monocytes"]]))
    sc <- score_populations(tm, thr, TRUE, spec, quiet = TRUE)
    expect_true(sc$masks[["HLA-DR low monocytes"]]) # still scored
    expect_identical(sc$labels, "Classical monocytes") # but not a label
    expect_error(
        resolve_population_parents(list(A = list(CD3 = "above", label = "no"))),
        "label must be true or false"
    )
    # also stripped when no population names a parent
    s2 <- resolve_population_parents(list(
        A = list(CD3 = "above", label = FALSE)
    ))
    expect_identical(names(s2$A), "CD3")
    expect_identical(attr(s2, "no_label"), "A")
})

test_that("competing claims are counted per set of definitions", {
    tm <- cbind(CD3 = 0, CD56 = c(5, 5, 0), CD14 = 0, CD16 = c(5, 0, 5))
    thr <- c(CD3 = 1, CD56 = 1, CD14 = 1, CD16 = 1)
    spec <- resolve_population_parents(list(
        `NK cells` = list(CD3 = "below", CD56 = "above"),
        `Non-classical monocytes` = list(
            CD3 = "below",
            CD14 = "below",
            CD16 = "above"
        )
    ))
    sc <- score_populations(tm, thr, rep(TRUE, 3), spec, quiet = TRUE)
    r <- sc$overlap_resolution
    expect_identical(
        r$competing_definitions,
        "NK cells | Non-classical monocytes"
    )
    expect_identical(r$rule, "ambiguous")
    expect_identical(r$cells, 1L)
    expect_equal(r$pct_of_parent, 100 / 3)
    expect_identical(
        sc$labels,
        c("Several definitions", "NK cells", "Non-classical monocytes")
    )
    expect_error(
        score_populations(
            tm,
            thr,
            rep(TRUE, 3),
            spec,
            quiet = TRUE,
            overlap_rule = "nearest"
        ),
        "should be one of"
    )
    # mask-only scoring returns no labels
    expect_null(
        score_populations(
            tm,
            thr,
            rep(TRUE, 3),
            spec,
            quiet = TRUE,
            labels = FALSE
        )$labels
    )
})

test_that("cuts_across declares a legitimate overlap without a common ancestor", {
    # The shipped config: NKT-like cells (CD3+ CD56+) cut across CD4 and CD8 T
    # cells, and no T-cell population is declared above them.
    cfg <- yaml::read_yaml(system.file(
        "config",
        "config_cohorts.yaml",
        package = "cyRAVEN"
    ))
    spec <- resolve_population_parents(cfg$populations)
    expect_setequal(
        attr(spec, "cuts_across")[["NKT-like cells"]],
        c("CD4 T cells", "CD8 T cells")
    )
    expect_false("cuts_across" %in% names(spec[["NKT-like cells"]]))
    tm <- cbind(CD3 = 5, CD4 = 5, CD8 = 0, Vd1 = 0, Vd2 = 0, CD56 = 5)
    thr <- c(CD3 = 1, CD4 = 1, CD8 = 1, Vd1 = 1, Vd2 = 1, CD56 = 1)
    small <- spec[c("CD4 T cells", "NKT-like cells")]
    attr(small, "cuts_across") <- attr(spec, "cuts_across")
    sc <- score_populations(tm, thr, TRUE, small, quiet = TRUE)
    expect_identical(sc$overlaps$kind, "cross_cut")
    expect_identical(sc$overlaps$common_ancestor, "(declared: cuts_across)")
    expect_identical(sc$labels, "CD4 T cells")
    attr(small, "cuts_across") <- NULL
    expect_identical(
        score_populations(tm, thr, TRUE, small, quiet = TRUE)$labels,
        "Several definitions"
    )
    expect_error(
        resolve_population_parents(list(
            A = list(CD3 = "above", cuts_across = "B")
        )),
        "does not declare"
    )
})
