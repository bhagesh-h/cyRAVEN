test_that("background wells are read from the sample sheet", {
    smap <- data.frame(
        sample_id = c("u", "s1", "s2", "x"),
        background_sample = c("", "u", "u", "missing")
    )
    expect_message(
        bm <- background_map(smap, c("u", "s1", "s2", "x")),
        "not in this run"
    )
    expect_identical(bm, c(s1 = "u", s2 = "u", u = "u"))
    expect_length(background_map(data.frame(sample_id = "a"), "a"), 0L)
})

test_that("an unstimulated well sets functional cuts at its 99.9th percentile", {
    set.seed(3)
    n <- 20000
    tmat <- cbind(
        CD4 = c(stats::rnorm(n / 2, 3), stats::rnorm(n / 2, 0)),
        IFNg = stats::rnorm(n, 0.5, 0.3)
    )
    masks <- list(`CD4 T cells` = tmat[, "CD4"] > 1.5)
    spec <- list(
        `CD4 T cells` = list(CD4 = "above"),
        `IFNg+ CD4 T cells` = list(CD4 = "above", IFNg = "above")
    )
    attr(spec, "cut_scope") <- list(
        `CD4 T cells` = list(CD4 = NA_character_),
        `IFNg+ CD4 T cells` = list(CD4 = NA_character_, IFNg = "CD4 T cells")
    )
    bc <- background_cuts(tmat, masks, spec, markers = "IFNg")
    expect_named(bc, "CD4 T cells")
    expect_lt(
        abs(
            mean(tmat[masks[[1]], "IFNg"] > bc[["CD4 T cells"]][["IFNg"]]) -
                0.001
        ),
        5e-4
    )
    # too few parent events: no cut
    few <- seq(1, n, by = 13)
    expect_lt(sum(masks[[1]][few]), 1000)
    expect_length(
        background_cuts(
            tmat[few, ],
            list(`CD4 T cells` = masks[[1]][few]),
            spec,
            "IFNg"
        ),
        0L
    )
    # a marker cut on the CD45+ cells is not a functional cut within a parent
    expect_length(background_cuts(tmat, masks, spec, "CD4"), 0L)

    freq <- data.frame(
        sample_id = rep(c("u", "s"), each = 2),
        population = rep(c("CD4 T cells", "IFNg+ CD4 T cells"), 2),
        pct_of_cd45_pos = c(50, 0.05, 48, 1.2)
    )
    scoped <- data.frame(
        sample_id = c("u", "s"),
        marker = "IFNg",
        within = "CD4 T cells",
        source = "background_q999"
    )
    f <- background_frequencies(freq, c(s = "u", u = "u"), scoped, spec)
    expect_identical(f$background_sample, c(NA, "u", NA, "u"))
    expect_equal(f$pct_background, c(NA, 0.05, NA, 0.05))
    expect_equal(f$pct_minus_background, c(NA, NA, NA, 1.15))
})

test_that("derive_scoped_cuts tells a three-argument resolver the parent", {
    set.seed(4)
    n <- 4000
    tmat <- cbind(
        CD4 = c(stats::rnorm(n / 2, 3), stats::rnorm(n / 2, 0)),
        IFNg = stats::rnorm(n, 0.5, 0.3)
    )
    spec <- list(
        `CD4 T cells` = list(CD4 = "above"),
        `IFNg+ CD4 T cells` = list(CD4 = "above", IFNg = "above")
    )
    attr(spec, "cut_scope") <- list(
        `CD4 T cells` = list(CD4 = NA_character_),
        `IFNg+ CD4 T cells` = list(CD4 = NA_character_, IFNg = "CD4 T cells")
    )
    attr(spec, "parents") <- list(
        `CD4 T cells` = NA_character_,
        `IFNg+ CD4 T cells` = "CD4 T cells"
    )
    seen <- character(0)
    sc <- derive_scoped_cuts(
        tmat,
        c(CD4 = 1.5),
        rep(TRUE, n),
        spec,
        resolve = function(k, x, P) {
            seen <<- c(seen, P)
            list(threshold = 9, source = "test", needs_review = FALSE)
        }
    )
    expect_identical(unique(seen), "CD4 T cells")
    expect_identical(sc[["CD4 T cells"]]$thr[["IFNg"]], 9)
})

test_that("a parent too small for a cut can take one from small_parent", {
    set.seed(5)
    n <- 150
    tmat <- cbind(
        CD3 = stats::rnorm(n, 3),
        CD4 = c(stats::rnorm(n / 2, 3), stats::rnorm(n / 2, 0))
    )
    spec <- list(
        `T cells` = list(CD3 = "above"),
        `CD4 T cells` = list(CD3 = "above", CD4 = "above")
    )
    attr(spec, "cut_scope") <- list(
        `T cells` = list(CD3 = NA_character_),
        `CD4 T cells` = list(CD3 = NA_character_, CD4 = "T cells")
    )
    attr(spec, "parents") <- list(
        `T cells` = NA_character_,
        `CD4 T cells` = "T cells"
    )
    none <- derive_scoped_cuts(tmat, c(CD3 = 1, CD4 = 1.5), rep(TRUE, n), spec)
    expect_true(is.na(none[["T cells"]]$thr[["CD4"]]))
    fb <- derive_scoped_cuts(
        tmat,
        c(CD3 = 1, CD4 = 1.5),
        rep(TRUE, n),
        spec,
        small_parent = function(k, P, n) {
            list(
                threshold = 1.5,
                source = "cd45_valley_fallback",
                needs_review = FALSE
            )
        }
    )
    expect_identical(fb[["T cells"]]$thr[["CD4"]], 1.5)
    expect_identical(
        fb[["T cells"]]$details[["CD4"]]$source,
        "cd45_valley_fallback"
    )
})
