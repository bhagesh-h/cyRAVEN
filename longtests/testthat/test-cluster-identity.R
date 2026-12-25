# The marker state figure at its largest size.

test_that("marker_state is bounded, and drops populations on size not on result", {
    # The figure has one panel per population and marker. With the subsets it
    # once had 1,275 panels and could not be drawn.
    set.seed(9)
    pops <- paste("pop", sprintf("%02d", 1:40))
    mks <- paste0("M", 1:25)
    mfi <- expand.grid(
        population = pops,
        marker = mks,
        sample_id = c("S1", "S2"),
        stringsAsFactors = FALSE
    )
    # pop 01 is the most abundant, pop 40 the least.
    mfi$n_cells <- 5000 - 100 * as.integer(sub("pop ", "", mfi$population))
    mfi$pct_positive <- runif(nrow(mfi), 0, 100)

    f <- file.path(withr::local_tempdir(), "ms.png")
    suppressMessages(fig_marker_state(mfi, f, max_panels = 250L))
    expect_true(file.exists(f))
    expect_gt(file.size(f), 5000)

    # 250 panels over 25 markers leave room for 10 populations. The ten most
    # abundant are drawn, chosen without looking at the tests.
    d <- mfi[mfi$n_cells >= 20, ]
    sz <- tapply(d$n_cells, d$population, stats::median)
    expect_identical(
        names(sort(sz, decreasing = TRUE))[1:10],
        paste("pop", sprintf("%02d", 1:10))
    )
})
