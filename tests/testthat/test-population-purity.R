# G3: lineage markers of competing definitions, read inside each population.

purity_spec <- function() {
    resolve_population_parents(list(
        `T cells` = list(CD3 = "above"),
        `CD4 T cells` = list(parent = "T cells", CD4 = "above"),
        `NKT cells` = list(parent = "T cells", CD56 = "above"),
        `B cells` = list(CD3 = "below", CD19 = "above"),
        `NK cells` = list(CD3 = "below", CD56 = "above"),
        Monocytes = list(CD3 = "below", CD14 = "above"),
        `Intermediate monocytes` = list(parent = "Monocytes", CD16 = "above"),
        `Non-classical monocytes` = list(
            CD3 = "below",
            CD14 = "below",
            CD16 = "above"
        )
    ))
}

test_that("only lineage markers of definitions that could claim the cells are read", {
    pm <- purity_markers(purity_spec())
    # NK cells and B cells could hold the same CD3- cells; T cells cannot (CD3)
    expect_setequal(names(pm[["Non-classical monocytes"]]), c("CD19", "CD56"))
    expect_identical(pm[["Non-classical monocytes"]][["CD56"]], "NK cells")
    # Monocytes: CD16 belongs to its own subset (intermediate), so it is not
    # read
    expect_false("CD16" %in% names(pm[["Monocytes"]]))
    expect_true(all(c("CD19", "CD56") %in% names(pm[["Monocytes"]])))
    # CD4 T cells and NKT cells cut across each other inside T cells: no CD56
    expect_false("CD56" %in% names(pm[["CD4 T cells"]]))
    # CD3+ populations read nothing from CD3- definitions
    expect_null(pm[["T cells"]])
})

test_that("a population holding another lineage's cells shows a minimum inside it", {
    withr::local_seed(3)
    # 1,000 non-classical monocytes, of which 400 are CD56-bright NK cells
    n <- 1000
    cd56 <- c(stats::rnorm(600, 0, 0.3), stats::rnorm(400, 4, 0.3))
    tm <- cbind(
        CD3 = 0,
        CD14 = 0,
        CD16 = 4,
        CD19 = stats::rnorm(n, 0, 0.3),
        CD56 = cd56,
        CD4 = 0
    )
    thr <- c(CD3 = 1, CD14 = 1, CD16 = 1, CD19 = 2, CD56 = 2, CD4 = 1)
    spec <- purity_spec()
    sc <- suppressMessages(score_populations(
        tm,
        thr,
        rep(TRUE, n),
        spec,
        quiet = TRUE
    ))
    pops <- list(s1 = list(scored = sc, tmat = tm, thresholds = thr))
    d <- population_purity(pops, spec)
    r <- d[d$population == "Non-classical monocytes" & d$marker == "CD56", ]
    expect_equal(r$pct_above_cut, 40)
    expect_true(r$valley_inside)
    expect_identical(r$claimed_by, "NK cells")
    r19 <- d[d$population == "Non-classical monocytes" & d$marker == "CD19", ]
    expect_equal(r19$pct_above_cut, 0)
    expect_false(r19$valley_inside)
    # a marker with no cut in this sample is skipped, not an error
    pops2 <- list(
        s1 = list(
            scored = sc,
            tmat = tm,
            thresholds = thr[names(thr) != "CD19"]
        )
    )
    d3 <- population_purity(pops2, spec)
    expect_false(any(d3$marker == "CD19"))
    # too few cells: no minimum test
    d2 <- population_purity(pops, spec, min_events = 5000L)
    expect_true(all(is.na(d2$valley_inside)))
})
