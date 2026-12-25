test_that("only pairs a metal can spill into are screened", {
    r <- mass_spill_routes(c(
        "Yb171",
        "Yb172",
        "Yb174",
        "Nd142",
        "Gd158",
        "Pr141",
        NA
    ))
    k <- paste(r$source, r$receiver)
    expect_setequal(k[r$route == "M+1"], c("Yb171 Yb172", "Pr141 Nd142"))
    expect_setequal(k[r$route == "M-1"], c("Yb172 Yb171", "Nd142 Pr141"))
    expect_setequal(
        k[r$route == "M+16 (oxide)"],
        c("Nd142 Gd158", "Gd158 Yb174")
    )
    expect_setequal(
        k[r$route == "isotope of the same element"],
        c("Yb171 Yb174", "Yb174 Yb171", "Yb172 Yb174", "Yb174 Yb172")
    )
    expect_false(any(k %in% c("Nd142 Yb171", "Gd158 Nd142")))
})

# source on Yb172, 3% of it on Yb173; Yb174 is a marker of its own
spill_synth <- function(n = 8000L, s = 0.03) {
    withr::with_seed(3, {
        src <- ifelse(
            seq_len(n) %% 4 == 0,
            stats::rgamma(n, 6, 6 / 1500),
            stats::rexp(n, 1)
        )
        mk <- ifelse(
            seq_len(n) %% 10 == 1,
            stats::rgamma(n, 8, 8 / 80),
            stats::rexp(n, 1)
        )
        true <- cbind(Yb172 = src, Yb173 = stats::rexp(n, 1), Yb174 = mk)
        m <- diag(3)
        dimnames(m) <- list(colnames(true), colnames(true))
        m["Yb172", "Yb173"] <- s
        x <- matrix(
            stats::rpois(3 * n, true %*% m),
            n,
            dimnames = dimnames(true)
        )
        list(x = x, true = true, m = m)
    })
}

test_that("the bound holds the spillover and names its source", {
    d <- spill_synth()
    s <- mass_spill_slope(d$x[, "Yb172"], d$x[, "Yb173"], 10)
    expect_equal(s[["slope"]], 0.03, tolerance = 0.1)
    cut <- c(Yb173 = 10, Yb174 = 20)
    r <- mass_spillover_check(
        d$x,
        cut,
        c(Yb172 = "CD3", Yb173 = "CD8", Yb174 = "CD4"),
        masks = list(T = d$x[, "Yb172"] > 200)
    )
    b <- r$pairs$bound[r$pairs$source == "Yb172" & r$pairs$receiver == "Yb173"]
    expect_gte(b, 0.03)
    expect_lte(b, 0.05)
    p <- r$positive
    # every CD8 positive is spillover, the CD4 cells are real
    expect_gt(p$pct_explained[p$marker == "CD8" & p$population == "CD45+"], 95)
    expect_equal(
        p$main_source[p$marker == "CD8" & p$population == "CD45+"],
        "CD3 (Yb172)"
    )
    expect_lt(p$pct_explained[p$marker == "CD4" & p$population == "CD45+"], 10)
    expect_equal(unique(p$basis), "upper bound")
    t <- mass_spillover_tables(list(a = r, b = NULL, c = r))
    expect_equal(unique(t$pairs$samples), 2L)
    expect_setequal(unique(t$positive$sample_id), c("a", "c"))
    expect_null(mass_spillover_tables(list(a = NULL)))
})

test_that("the correction solves every event as non-negative least squares", {
    d <- spill_synth()
    a <- nnls_compensate(d$x, d$m)
    expect_true(all(a >= 0))
    # what is left is counting noise: the correction removes the mean
    expect_gt(mean(d$x[, "Yb173"] > 10), 0.24)
    expect_lt(mean(a[, "Yb173"] > 10), 0.04)
    # the optimality conditions of each event: gradient 0 where positive, >= 0
    # at 0
    g <- (a %*% d$m - d$x) %*% t(d$m)
    expect_lt(max(abs(g[a > 0])), 0.05)
    expect_gt(min(g[a == 0]), -0.05)
    # without noise it returns the truth
    expect_equal(
        nnls_compensate(d$true %*% d$m, d$m, tol = 1e-8),
        d$true,
        tolerance = 1e-6
    )
    r <- mass_spillover_check(
        d$x,
        c(Yb173 = 10),
        c(Yb172 = "CD3", Yb173 = "CD8"),
        corrected = a
    )
    expect_equal(unique(r$positive$basis), "supplied matrix")
    expect_gt(r$positive$pct_explained[1], 85)
})

test_that("a supplied matrix is matched by isotope and applied to a mass file", {
    f <- tempfile(fileext = ".csv")
    # CATALYST's layout: single stains in rows, every channel in columns
    m <- matrix(
        c(1, 0.03, 0, 0, 1, 0.01),
        2,
        byrow = TRUE,
        dimnames = list(
            c("Yb172Di", "Yb173Di"),
            c("Yb172Di", "Yb173Di", "Yb174Di")
        )
    )
    utils::write.csv(m, f)
    expect_error(read_spillover_file(f), "not a square")
    s <- read_spillover_file(f, "mass")
    expect_equal(unname(s[3, ]), c(0, 0, 1))
    expect_equal(s[1, 2], 0.03, ignore_attr = TRUE)
    d <- spill_synth()
    x <- cbind(Time = 1, d$x)
    colnames(x)[-1] <- paste0("X.", colnames(d$x), ".Di")
    y <- suppressMessages(maybe_compensate(x, list(), s, platform = "mass"))
    expect_match(
        attr(y, "compensation"),
        "^compensated.*--spillover.*non-negative"
    )
    expect_equal(y[, "Time"], x[, "Time"])
    expect_lt(mean(y[, "X.Yb173.Di"] > 10), 0.04)
    expect_equal(
        gating_ml_compensation(list(list(
            compensation = attr(y, "compensation")
        ))),
        "uncompensated"
    )
    expect_match(
        attr(
            maybe_compensate(
                x[, 1, drop = FALSE],
                list(),
                s,
                platform = "mass"
            ),
            "compensation"
        ),
        "^not applied"
    )
    utils::write.csv(
        matrix(c(1, -0.1, 0, 1), 2, dimnames = list(c("a", "b"), c("a", "b"))),
        f
    )
    expect_error(read_spillover_file(f, "mass"), "below 0")
})
