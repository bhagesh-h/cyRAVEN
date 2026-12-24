# The simulated cohort of the help pages: its documented differences are found.

test_that("the simulated files are readable and hold what the sheet says", {
    withr::local_seed(1)
    p <- simulate_cohort(withr::local_tempdir(), n_donors = 4, n_cells = 300)
    s <- utils::read.csv(p$samples)
    expect_identical(list.files(p$fcs), s$file)
    expect_identical(s$cohort, rep(c("control", "patient"), 2))
    rd <- read_fcs_resolved(file.path(p$fcs, s$file[1]))
    expect_identical(rd$n_events, 300L)
    expect_true(all(
        c("CD45", "Viability", "CD3", "CD38") %in% names(rd$marker_cols)
    ))
})

test_that("the gated cohort shows the differences that were put in", {
    withr::local_seed(1)
    x <- example_cohort()
    expect_true(all(x$thresholds$source == "valley"))
    m <- function(d, v) tapply(d[[v]], x$group_of[d$sample_id], stats::median)
    cd4 <- m(x$freq[x$freq$population == "CD4 T cells", ], "pct_of_cd45_pos")
    expect_equal(
        as.numeric(cd4[c("control", "patient")]),
        c(34, 20),
        tolerance = 0.1
    )
    cd38 <- m(
        x$mfi[x$mfi$population == "CD8 T cells" & x$mfi$marker == "CD38", ],
        "pct_positive"
    )
    expect_equal(
        as.numeric(cd38[c("control", "patient")]),
        c(25, 60),
        tolerance = 0.1
    )
    # cells table: one row per CD45+ cell, traceable to the event it came from
    expect_identical(
        nrow(x$cells),
        sum(vapply(x$gates, function(g) sum(g$masks$cd45_pos), 1L))
    )
    i <- x$cells$sample_id == "S02"
    expect_equal(
        x$cells$CD3[i],
        unname(x$pops$S02$tmat[x$cells$event_index[i], "CD3"])
    )
})
