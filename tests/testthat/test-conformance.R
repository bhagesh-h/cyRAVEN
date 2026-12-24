# =============================================================================
# Conformance of a run against a baseline written from an earlier one
# =============================================================================

test_that("a specification fingerprint ignores order and catches redefinition", {
    a <- list(`CD4 T cells` = list(CD3 = "above", CD4 = "above", CD8 = "below"))
    b <- list(`CD4 T cells` = list(CD8 = "below", CD3 = "above", CD4 = "above"))
    c2 <- list(`CD4 T cells` = list(CD3 = "above", CD4 = "above"))
    expect_identical(spec_fingerprint(a), spec_fingerprint(b))
    expect_false(identical(spec_fingerprint(a), spec_fingerprint(c2)))
})

test_that("a baseline round-trips and a run compared against itself passes", {
    thr <- synth_thresholds()
    fq <- synth_freq()
    spec <- list(
        `CD4 T cells` = list(CD3 = "above", CD4 = "above"),
        `B cells` = list(CD19 = "above")
    )
    p <- withr::local_tempfile(fileext = ".rds")

    write_spec_baseline(p, thr, fq, spec)
    bl <- read_spec_baseline(p)
    expect_identical(bl$spec, spec_fingerprint(spec))

    cf <- specification_conformance(thr, fq, spec, bl)
    expect_identical(cf$summary$n_fail, 0L)
    expect_null(cf$spec_changes)
    # A run against its own baseline has moved nowhere.
    expect_true(all(cf$markers$robust_z[is.finite(cf$markers$robust_z)] < 1e-6))
})

test_that("a cohort that moved as a whole fails, where the peer check cannot", {
    # The CD3 cut of every sample is shifted by the same amount. The samples
    # agree with each other, so only a comparison with a saved baseline shows
    # it.
    thr <- synth_thresholds()
    fq <- synth_freq()
    spec <- list(`B cells` = list(CD19 = "above"))
    p <- withr::local_tempfile(fileext = ".rds")
    write_spec_baseline(p, thr, fq, spec)

    drifted <- thr
    drifted$threshold[drifted$marker == "CD3"] <-
        drifted$threshold[drifted$marker == "CD3"] + 3
    cf <- specification_conformance(drifted, fq, spec, read_spec_baseline(p))

    cd3 <- cf$markers[cf$markers$marker == "CD3", ]
    expect_identical(cd3$verdict, "fail")
    expect_gt(cf$summary$n_fail, 0L)
    # Markers that did not move are not swept up with it.
    expect_true(all(cf$markers$verdict[cf$markers$marker != "CD3"] == "pass"))
})

test_that("a changed transform is reported once, not as fifty drifted markers", {
    thr <- synth_thresholds()
    fq <- synth_freq()
    spec <- list(`B cells` = list(CD19 = "above"))
    p <- withr::local_tempfile(fileext = ".rds")
    write_spec_baseline(p, thr, fq, spec, opt = list(transform = "arcsinh"))

    cf <- specification_conformance(
        thr,
        fq,
        spec,
        read_spec_baseline(p),
        transform = "logicle"
    )
    expect_true(cf$summary$transform_changed)
    expect_true(all(cf$markers$verdict == "not comparable"))
    expect_identical(cf$summary$n_fail, 0L)
})

test_that("a redefined population is not comparable rather than drifting", {
    thr <- synth_thresholds()
    fq <- synth_freq()
    old <- list(`CD4 T cells` = list(CD3 = "above", CD4 = "above"))
    new <- list(
        `CD4 T cells` = list(CD3 = "above", CD4 = "above", CD8 = "below"),
        `NK cells` = list(CD56 = "above")
    )
    p <- withr::local_tempfile(fileext = ".rds")
    write_spec_baseline(p, thr, fq, old)

    cf <- specification_conformance(thr, fq, new, read_spec_baseline(p))
    expect_true(cf$summary$spec_changed)
    expect_true("CD4 T cells" %in% cf$spec_changes$population)
    expect_identical(
        cf$spec_changes$change[cf$spec_changes$population == "CD4 T cells"],
        "redefined"
    )
    expect_true(
        "NK cells" %in%
            cf$spec_changes$population[cf$spec_changes$change == "added"]
    )
    # its frequencies are not compared
    r <- cf$populations[cf$populations$population == "CD4 T cells", ]
    expect_identical(r$verdict, "not comparable")
    expect_true(is.na(r$robust_z))
})

test_that("reading something that is not a baseline fails clearly", {
    p <- withr::local_tempfile(fileext = ".rds")
    saveRDS(list(a = 1), p)
    expect_error(read_spec_baseline(p), "not a cyRAVEN baseline")
    expect_error(read_spec_baseline(tempfile()), "baseline not found")
})

test_that("cuts are compared in instrument units when the cofactor changed", {
    # The same instrument-unit cuts under a cofactor re-derived from the data
    # are different numbers on the transformed axis, by log(c2 / c1) in the log
    # region; compared there a fourfold change reads as drift, compared in
    # instrument units it does not.
    thr <- synth_thresholds()
    fq <- synth_freq()
    spec <- list(`B cells` = list(CD19 = "above"))
    tr_old <- list(P1 = make_transform("arcsinh", cofactor = 150))
    tr_new <- list(P1 = make_transform("arcsinh", cofactor = 600))
    p <- withr::local_tempfile(fileext = ".rds")
    write_spec_baseline(
        p,
        thr,
        fq,
        spec,
        opt = list(transform = "arcsinh"),
        transforms = tr_old
    )
    moved <- thr
    moved$threshold <- asinh(sinh(thr$threshold) * 150 / 600)
    bl <- read_spec_baseline(p)

    naive <- specification_conformance(moved, fq, spec, bl)
    expect_true(any(naive$markers$verdict %in% c("qualify", "fail")))
    cf <- specification_conformance(moved, fq, spec, bl, transforms = tr_new)
    expect_true(all(cf$markers$verdict == "pass"))
    expect_true(all(cf$markers$robust_z < 1e-6))

    # A baseline written before transforms were stored is rebuilt from its
    # cofactor.
    bl$transforms <- NULL
    bl$cofactors <- list(P1 = 150)
    old <- specification_conformance(moved, fq, spec, bl, transforms = tr_new)
    expect_true(all(old$markers$verdict == "pass"))
})

test_that("a cut placed by a control in the baseline and by the data now is not a pass", {
    # In one study a control with several dyes left out set the cut of twelve
    # markers in every sample. The baseline then had no spread, the tolerance
    # was the minimum of 0.25, and a batch without the control passed although
    # CCR9 moved from 0.72 to 0.09. The two medians come from two methods.
    thr <- synth_thresholds()
    fq <- synth_freq()
    spec <- list(`B cells` = list(CD19 = "above"))
    m1 <- thr$marker[1]
    base <- thr
    base$threshold[base$marker == m1] <- 1.5 # one control, one value
    base$source[base$marker == m1] <- "fmm_q995"
    p <- withr::local_tempfile(fileext = ".rds")
    write_spec_baseline(p, base, fq, spec)
    bl <- read_spec_baseline(p)
    expect_equal(bl$markers$control_rate[bl$markers$marker == m1], 1)

    now <- thr # data-derived, slightly lower
    now$threshold[now$marker == m1] <- now$threshold[now$marker == m1] - 0.5
    cf <- specification_conformance(now, fq, spec, bl)
    row <- cf$markers[cf$markers$marker == m1, ]
    expect_identical(row$verdict, "method changed")
    expect_true(is.finite(row$robust_z)) # the distance is still shown
    expect_match(row$note, "control tube")
    expect_identical(cf$summary$n_method_changed, 1L)
    # Markers placed the same way in both runs are judged as before.
    expect_false(any(
        cf$markers$verdict[cf$markers$marker != m1] == "method changed"
    ))

    # A baseline written before control_rate existed is not second-guessed.
    bl_old <- bl
    bl_old$markers$control_rate <- NULL
    cf_old <- specification_conformance(now, fq, spec, bl_old)
    expect_false(any(cf_old$markers$verdict == "method changed"))
})
