# three batches, the third shifted and stretched; the same two donors in each
anchor_synth <- function(seed = 1L, n = 3000L) {
    withr::with_seed(seed, {
        one <- function(shift, scale, m = 4) {
            x <- c(stats::rnorm(n, 0, 0.3), stats::rnorm(n / 2, m, 0.4))
            cbind(CD3 = x * scale + shift, CD4 = stats::rnorm(length(x)))
        }
        list(
            values = list(
                one(0, 1),
                one(0.2, 1),
                one(1, 1.2),
                one(0, 1, 3),
                one(0.2, 1, 3),
                one(1, 1.2, 3)
            ),
            batch = rep(c("b1", "b2", "b3"), 2),
            anchors = data.frame(
                sample_id = paste0("s", 1:6),
                set = rep(c("A", "B"), each = 3),
                donor = rep(c("d1", "d2"), each = 3),
                role = rep(c("fit", "held out"), each = 3)
            )
        )
    })
}

test_that("the sheet says which samples are anchors and which are held out", {
    expect_null(anchor_samples(data.frame(sample_id = "a")))
    expect_null(anchor_samples(data.frame(sample_id = "a", anchor = "FALSE")))
    s <- data.frame(
        sample_id = letters[1:4],
        anchor = c("TRUE", "yes", "", NA),
        anchor_set = c("B", "", "", "")
    )
    a <- anchor_samples(s)
    expect_equal(a$sample_id, c("a", "b"))
    expect_equal(a$role, c("held out", "fit"))
    s$anchor_set <- c("x", "y", "", "")
    expect_equal(anchor_samples(s)$role, c("fit", "held out"))
})

test_that("maps learned on one donor bring another donor's batches together", {
    d <- anchor_synth()
    f <- d$anchors$role == "fit"
    fit <- fit_anchor_maps(d$values[f], d$batch[f], c("CD3", "CD4", "absent"))
    expect_equal(fit$batches, c("b1", "b2", "b3"))
    expect_equal(names(fit$maps$b1), c("CD3", "CD4"))
    q <- anchor_marker_qc(d$values, d$anchors, d$batch, fit)
    h <- q[q$role == "held out" & q$marker == "CD3", ]
    expect_gt(h$emd_before, 0.5)
    expect_lt(h$emd_after, 0.2 * h$emd_before)
    expect_lt(h$change_pct, -80)
})

test_that("a map keeps the order of cells and goes on beyond the anchors' range", {
    d <- anchor_synth()
    fit <- fit_anchor_maps(d$values[1:3], d$batch[1:3], "CD3")
    x <- cbind(CD3 = sort(c(d$values[[3]][, "CD3"], -5, 12, 15)), other = 1)
    y <- apply_anchor_maps(x, rep("b3", nrow(x)), fit)
    expect_false(is.unsorted(y[, "CD3"]))
    expect_equal(y[, "other"], x[, "other"])
    expect_equal(diff(utils::tail(y[, "CD3"], 2)), 3)
    # a batch without anchors is not touched
    expect_equal(apply_anchor_maps(x, rep("b9", nrow(x)), fit), x)
})

test_that("frequencies of the anchors give the technical spread", {
    a <- data.frame(
        sample_id = c("s1", "s2"),
        set = "A",
        donor = "d",
        role = "fit"
    )
    fr <- data.frame(
        sample_id = c("s1", "s2", "x"),
        population = "T",
        pct_of_cd45_pos = c(40, 60, 1)
    )
    r <- anchor_frequency_qc(fr, a, c(s1 = "b1", s2 = "b2", x = "b1"))
    expect_equal(r$mean_pct, 50)
    expect_equal(r$cv_pct, round(100 * stats::sd(c(40, 60)) / 50, 2))
    expect_null(anchor_frequency_qc(fr, a, c(s1 = "b1", s2 = "b1")))
})

test_that("anchors correct a design in which batch and group coincide", {
    d <- anchor_synth()
    ids <- d$anchors$sample_id
    values <- stats::setNames(d$values, ids)
    batch_of <- stats::setNames(d$batch, ids)
    x <- rbind(d$values[[4]], d$values[[6]])
    b <- rep(c("b1", "b3"), each = nrow(x) / 2)
    g <- rep(c("case", "control"), each = nrow(x) / 2)
    r <- suppressMessages(correct_batch_anchor(
        x,
        b,
        g,
        values,
        d$anchors,
        batch_of
    ))
    expect_true(r$corrected)
    expect_equal(r$cramers_v, 1, tolerance = 0.01)
    expect_setequal(r$markers, c("CD3", "CD4"))
    expect_true("held out" %in% r$qc$role)
    gap <- function(m) abs(diff(tapply(m[, "CD3"], b, stats::median)))
    expect_lt(gap(r$tmat), 0.2 * gap(x))
})

test_that("a batch without an anchor stops the correction for every batch", {
    d <- anchor_synth()
    ids <- d$anchors$sample_id
    keep <- c(1, 2, 4, 5)
    values <- stats::setNames(d$values, ids)[keep]
    batch_of <- stats::setNames(d$batch, ids)
    x <- rbind(d$values[[4]], d$values[[6]])
    b <- rep(c("b1", "b3"), each = nrow(x) / 2)
    r <- suppressMessages(correct_batch_anchor(
        x,
        b,
        NULL,
        values,
        d$anchors,
        batch_of
    ))
    expect_false(r$corrected)
    expect_identical(r$tmat, x)
    expect_match(r$reason, "b3")
    r <- suppressMessages(correct_batch_anchor(
        x,
        b,
        NULL,
        values,
        NULL,
        batch_of
    ))
    expect_false(r$corrected)
    expect_match(r$reason, "no anchor sample")
})

test_that("an anchor with a study group in the sheet stays out of the cluster tests", {
    g <- c(a = "x", b = "y", c = "x")
    s <- data.frame(sample_id = c("a", "b", "c"), anchor = c("TRUE", "", ""))
    expect_equal(ungroup_anchors(g, s), c(a = NA, b = "y", c = "x"))
    expect_equal(ungroup_anchors(g, s[, "sample_id", drop = FALSE]), g)
    expect_null(ungroup_anchors(NULL, s))
})

test_that("the batch step finds the group where the statistics find it", {
    s <- data.frame(
        sample_id = c("a", "b", "c"),
        patient_id = c("p1", "p2", "p3")
    )
    p <- data.frame(patient_id = c("p1", "p2", "p3"), cohort = c("x", "y", ""))
    expect_equal(sample_groups(p, s), c(a = "x", b = "y"))
    expect_equal(
        sample_groups(p, s, "cohort"),
        sample_groups(NULL, cbind(s, cohort = p$cohort))
    )
    expect_null(sample_groups(NULL, s))
    expect_null(sample_groups(p, s, "arm"))
})
