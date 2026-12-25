# A longitudinal layout: 13 donors, 7 with three visits, 3 with the first only
# and 3 with the first two (30 samples). Counts out of a CD45+ parent, with
# donor and observation-level variation on the logit scale.
mixed_sim <- function(time_shift = 0, seed = 1, base_p = 0.05) {
    set.seed(seed)
    v <- c(
        rep(list(c("d0", "d3", "d7")), 7),
        rep(list("d0"), 3),
        rep(list(c("d0", "d3")), 3)
    )
    d <- do.call(
        rbind,
        lapply(seq_along(v), function(i) {
            data.frame(donor = sprintf("p%02d", i), time = v[[i]])
        })
    )
    d$sample_id <- paste(d$donor, d$time, sep = "_")
    d$group <- ifelse(as.integer(sub("p", "", d$donor)) %% 2 == 0, "B", "A")
    re <- stats::rnorm(13, 0, 0.6)[as.integer(sub("p", "", d$donor))]
    eta <- stats::qlogis(base_p) +
        re +
        time_shift * (d$time == "d7") +
        stats::rnorm(nrow(d), 0, 0.25)
    d$n_parent_events <- 15000L
    d$count <- stats::rbinom(nrow(d), d$n_parent_events, stats::plogis(eta))
    d$population <- "P"
    d
}
fit_sim <- function(d, group = FALSE, n_boot = 0L, ...) {
    stats_mixed_abundance(
        d,
        donor_of = stats::setNames(d$donor, d$sample_id),
        time_of = stats::setNames(d$time, d$sample_id),
        group_of = if (group) stats::setNames(d$group, d$sample_id),
        reference_time = "d0",
        n_boot = n_boot,
        ...
    )
}

test_that("every sample enters, incomplete donors included", {
    skip_if_not_installed("lme4")
    r <- fit_sim(mixed_sim())
    expect_equal(unique(r$n_samples), 30L)
    expect_equal(unique(r$n_donors), 13L)
    expect_setequal(r$term[r$row == "coefficient"], c("timed3", "timed7"))
    expect_equal(r$df[r$row == "term" & r$term == "time"], 2L)
})

test_that("a time effect is found and its estimate is on the logit scale", {
    skip_if_not_installed("lme4")
    r <- fit_sim(mixed_sim(time_shift = 0.8))
    expect_lt(r$p_lrt[r$row == "term" & r$term == "time"], 0.001)
    expect_lt(abs(r$estimate[r$term == "timed7"] - 0.8), 0.3)
    expect_true(
        r$ci_low[r$term == "timed7"] < 0.8 &&
            r$ci_high[r$term == "timed7"] > 0.8
    )
})

test_that("a between-donor group adds the group and interaction tests", {
    skip_if_not_installed("lme4")
    r <- fit_sim(mixed_sim(), group = TRUE)
    expect_setequal(r$term[r$row == "term"], c("time", "group", "time:group"))
    expect_equal(r$df[r$row == "term" & r$term == "time:group"], 2L)
})

test_that("the bootstrap p is a proper p and the global RNG is left alone", {
    skip_if_not_installed("lme4")
    d <- mixed_sim()
    set.seed(5)
    before <- stats::runif(1)
    set.seed(5)
    r <- fit_sim(d, n_boot = 19L, seed = 3L)
    expect_equal(stats::runif(1), before)
    pb <- r$p_bootstrap[r$row == "term"]
    expect_true(all(pb >= 1 / 20 & pb <= 1))
})

test_that("a population with too few samples holding cells is not fitted", {
    skip_if_not_installed("lme4")
    d <- mixed_sim(base_p = 0.00001)
    expect_null(fit_sim(d, min_cells = 3L, min_samples = 6L))
})

test_that("a crossed intercept not separable from the observation level does not shrink the intervals", {
    skip_if_not_installed("lme4")
    for (seed in 1:4) {
        d <- mixed_sim(seed = seed)
        # one sample a day
        day <- stats::setNames(paste0("day", seq_len(nrow(d))), d$sample_id)
        a <- fit_sim(d)
        b <- fit_sim(d, day_of = day)
        w <- function(r) {
            diff(unlist(r[r$term == "timed7", c("ci_low", "ci_high")]))
        }
        expect_gt(w(b) / w(a), 0.5)
    }
})
