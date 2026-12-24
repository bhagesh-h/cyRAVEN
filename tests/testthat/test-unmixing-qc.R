# Cohorts of five markers on five detectors. Each sample is stained alike,
# spills with one true matrix, and is compensated with the matrix given for it,
# so a wrong matrix in one sample is a real compensation error, not an edited
# table.
MK <- c("M1", "M2", "M3", "M4", "M5")
true_spill <- function() {
    m <- diag(5)
    m[cbind(c(1, 1, 2, 3, 4, 5), c(2, 3, 3, 4, 5, 1))] <- c(
        0.15,
        0.05,
        0.12,
        0.10,
        0.08,
        0.05
    )
    m
}
cohort_per_sample <- function(used, n = 12000, seed = 1, cores = 1L) {
    x <- cohort_state(used, n, seed)
    run_residual_spillover_report(
        x$pops,
        x$gates,
        list(p = list(inv = function(y, m) sinh(y) * 150)),
        stats::setNames(rep("p", length(used)), names(x$pops)),
        cores = cores
    )
}
cohort_state <- function(used, n = 12000, seed = 1) {
    s0 <- true_spill()
    pops <- gates <- list()
    for (i in seq_along(used)) {
        set.seed(seed * 100 + i)
        pos <- matrix(stats::runif(n * 5) < 0.25, n)
        x <- matrix(stats::rlnorm(n * 5, log(20000), 0.5), n) * pos
        raw <- x %*% s0 + stats::rnorm(n * 5, 0, 200)
        cmp <- raw %*% solve(used[[i]])
        id <- sprintf("S%02d", i)
        pops[[id]] <- list(
            tmat = `colnames<-`(asinh(cmp / 150), MK),
            thresholds = stats::setNames(rep(asinh(2000 / 150), 5), MK)
        )
        gates[[id]] <- list(masks = list(cd45_pos = rep(TRUE, n)))
    }
    list(pops = pops, gates = gates)
}

test_that("every sample is screened unless a cap is given", {
    r <- cohort_per_sample(rep(list(true_spill()), 9), n = 3000)
    expect_setequal(unique(r$per_sample$sample_id), sprintf("S%02d", 1:9))
})

test_that("screening samples at once changes no value", {
    skip_on_os("windows")
    m <- rep(list(true_spill()), 4)
    expect_identical(
        cohort_per_sample(m, n = 3000, cores = 2L),
        cohort_per_sample(m, n = 3000)
    )
})

test_that("the sample compensated with a wrong matrix is named, and only that one", {
    wrong <- true_spill()
    # three coefficients too large: three receivers over-compensated
    wrong[cbind(c(1, 2, 3), c(2, 3, 4))] <- c(0.25, 0.22, 0.20)
    used <- rep(list(true_spill()), 8)
    used[[5]] <- wrong
    v <- sample_unmixing_verdict(cohort_per_sample(used)$per_sample)
    expect_identical(v$samples$sample_id[1], "S05")
    expect_match(v$samples$verdict[1], "^check: too much subtracted")
    expect_match(v$samples$worst_over[1], "M1 -> M2", fixed = TRUE)
    expect_true(all(
        v$samples$worst_over[v$samples$n_over_sample_specific == 0L] == ""
    ))
    expect_true(all(
        v$samples$worst_under[v$samples$n_under_sample_specific == 0L] == ""
    ))
    expect_true(all(v$samples$n_pairs_compared <= v$samples$n_pairs_measured))
    expect_true(all(v$samples$verdict[-1] == "no sample-specific residual"))
    hit <- v$per_sample[v$per_sample$sample_specific == "over", ]
    expect_true(all(
        c("M1 M2", "M2 M3", "M3 M4") %in%
            paste(hit$source, hit$receiver)[hit$sample_id == "S05"]
    ))
})

test_that("an error all samples share names no sample: it is the pair table's to find", {
    wrong <- true_spill()
    wrong[cbind(c(1, 2, 3), c(2, 3, 4))] <- c(0.25, 0.22, 0.20)
    r <- cohort_per_sample(rep(list(wrong), 8))
    expect_true(all(
        sample_unmixing_verdict(r$per_sample)$samples$verdict ==
            "no sample-specific residual"
    ))
    expect_true(any(r$pairs$verdict == "too much subtracted"))
})

test_that("under-compensation is named apart, because co-expression looks the same", {
    wrong <- true_spill()
    wrong[cbind(c(1, 2, 3), c(2, 3, 4))] <- c(0.05, 0.02, 0)
    used <- rep(list(true_spill()), 8)
    used[[2]] <- wrong
    v <- sample_unmixing_verdict(cohort_per_sample(used)$per_sample)
    expect_identical(v$samples$sample_id[1], "S02")
    expect_match(
        v$samples$verdict[1],
        "too little subtracted in several pairs, or co-expression"
    )
    expect_identical(v$samples$n_over_sample_specific[1], 0L)
})

test_that("too few samples are reported as not assessed", {
    v <- sample_unmixing_verdict(
        cohort_per_sample(rep(list(true_spill()), 4), n = 3000)$per_sample
    )
    expect_true(all(
        v$samples$verdict == "not assessed: too few samples to compare"
    ))
    expect_null(sample_unmixing_verdict(NULL))
})

test_that("the figure is written when a pair is sample-specific, and skipped otherwise", {
    wrong <- true_spill()
    wrong[cbind(c(1, 2, 3), c(2, 3, 4))] <- c(0.25, 0.22, 0.20)
    used <- rep(list(true_spill()), 6)
    used[[5]] <- wrong
    dates <- stats::setNames(as.Date("2024-03-01") + 0:5, sprintf("S%02d", 1:6))
    v <- sample_unmixing_verdict(
        cohort_per_sample(used, n = 6000)$per_sample,
        dates = dates
    )
    expect_identical(
        v$samples$acquisition_date[v$samples$sample_id == "S05"],
        "2024-03-05"
    )
    f <- withr::local_tempfile(fileext = ".png")
    suppressMessages(fig_unmixing_qc(v, f))
    expect_figure_contract(f, "unmixing_qc")
    v$per_sample$sample_specific <- ""
    g <- withr::local_tempfile(fileext = ".png")
    expect_null(suppressMessages(fig_unmixing_qc(v, g)))
    expect_false(file.exists(g))
})

test_that("a named sample gets a figure of how far which markers shift", {
    wrong <- true_spill()
    wrong[cbind(c(1, 2, 3), c(2, 3, 4))] <- c(0.25, 0.22, 0.20)
    used <- rep(list(true_spill()), 6)
    used[[5]] <- wrong
    st <- cohort_state(used, n = 6000)
    v <- sample_unmixing_verdict(cohort_per_sample(used, n = 6000)$per_sample)
    f <- withr::local_tempfile(fileext = ".png")
    p <- suppressMessages(fig_unmixing_sample(
        v,
        "S05",
        st$pops,
        st$gates,
        f,
        reason = v$samples$verdict[1]
    ))
    expect_figure_contract(f, "unmixing_qc/S05")
    # Top: the sample stands outside the band on the side of its error, the
    # others inside.
    top <- p[[1]]
    mine <- top$data$sample_id == "S05" &
        grepl("M2 in M1", top$data$row, fixed = TRUE)
    expect_lt(top$data$shift[mine], -2)
    expect_true(all(abs(top$data$shift[top$data$sample_id != "S05"]) < 2))
    # Below: this sample's medians step down with the source, the typical one's
    # stand still.
    m <- Filter(function(l) inherits(l$geom, "GeomSegment"), p[[2]]$layers)[[
        1
    ]]$data
    move <- tapply(seq_len(nrow(m)), m$who, function(i) {
        m$med[i][m$step[i] == 4] - m$med[i][m$step[i] == 1]
    })
    expect_lt(move[["this sample"]], -0.5)
    expect_lt(abs(move[["a typical sample"]]), 0.25)
    # Both panels measure the same cells: the step from negative to bright, in
    # SD of the negatives, is the dot above.
    src <- sub("_.*| .*", "", sub(".* as ", "", p[[2]]$labels$title))
    rec <- sub(" .*", "", p[[2]]$labels$title)
    P <- st$pops[["S05"]]
    i <- which(st$gates[["S05"]]$masks$cd45_pos)
    own <- v$per_sample[
        v$per_sample$sample_id == "S05" &
            v$per_sample$source == src &
            v$per_sample$receiver == rec,
    ]
    neg <- P$tmat[i, src] <= P$thresholds[[src]] - own$band &
        P$tmat[i, rec] <= P$thresholds[[rec]]
    expect_equal(
        move[["this sample"]] / stats::sd(P$tmat[i, rec][neg]),
        2 * own$ssi_last_segment,
        tolerance = 0.1
    )
    expect_match(
        p[[2]]$labels$title,
        "falls as M[1-3] gets brighter: too much subtracted"
    )

    # A sample named for its matrix alone still gets its most deviating pairs.
    g <- withr::local_tempfile(fileext = ".png")
    expect_false(is.null(suppressMessages(
        fig_unmixing_sample(
            v,
            "S01",
            st$pops,
            st$gates,
            g,
            reason = "Spillover matrix to check"
        )
    )))
    expect_true(file.exists(g))
    expect_null(suppressMessages(fig_unmixing_sample(
        v,
        "absent",
        st$pops,
        st$gates,
        g
    )))
})
