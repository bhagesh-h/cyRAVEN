# Which columns are markers and which are used for the scatter gate

#' The classification read_fcs_resolved() applies, called on a parameter
#' block shaped like the one flowCore returns, without needing a file on disk.
resolve <- function(nm, desc, features = NULL) {
    r <- resolve_channels(nm, desc, features = features)
    list(
        markers = r$markers,
        scatter = r$scatter,
        height_only = r$height_only,
        height_markers = r$height_markers
    )
}

test_that("an area acquisition resolves area channels and ignores height", {
    # The rule that keeps a marker recorded twice from being counted twice.
    r <- resolve(
        nm = c("FSC-A", "FSC-H", "SSC-A", "CD3-A", "CD3-H", "CD4-A", "Time"),
        desc = c("FSC-A", "FSC-H", "SSC-A", "CD3", "CD3", "CD4", "Time")
    )
    expect_setequal(names(r$markers), c("CD3", "CD4"))
    expect_false(r$height_only)
    # The height duplicate of CD3 is not a second marker.
    expect_length(r$markers, 2L)
    expect_identical(unname(r$scatter[["FSC-A"]]), 1L)
})

test_that("a height-only acquisition resolves its markers rather than none", {
    # Older instruments record only the height. The rule to use the area then
    # found no marker at all.
    r <- resolve(
        nm = c("FSC-H", "SSC-H", "FL1-H", "FL2-H", "FL3-H", "FL4-H", "Time"),
        desc = c(
            "FSC-Height",
            "SSC-Height",
            "CD15",
            "CD45",
            "CD14",
            "CD33",
            "Time"
        )
    )
    expect_true(r$height_only)
    expect_setequal(names(r$markers), c("CD15", "CD45", "CD14", "CD33"))
})

test_that("the scatter gate falls back to height when no area channel exists", {
    # derive_scatter_gate() needs FSC-A and SSC-A by name, so the height takes
    # their place.
    r <- resolve(
        nm = c("FSC-H", "SSC-H", "FL1-H", "Time"),
        desc = c("FSC-Height", "SSC-Height", "CD15", "Time")
    )
    expect_true(all(c("FSC-A", "SSC-A") %in% names(r$scatter)))
    # They are the height columns, so the singlet gate needs the check below.
    expect_identical(unname(r$scatter[["FSC-A"]]), unname(r$scatter[["FSC-H"]]))
})

test_that("area and height are chosen per detector, not per file", {
    # A file with the area of one detector and the height of the others, as
    # flowCore's FACSCalibur example. Only the marker with an area was kept
    # before.
    r <- resolve(
        nm = c("FSC-H", "SSC-H", "FL1-H", "FL2-H", "FL2-A", "FL4-H", "Time"),
        desc = c("FSC-Height", "SSC-Height", "CD15", "CD45", NA, "CD33", "Time")
    )
    expect_false(r$height_only)
    expect_setequal(names(r$markers), c("CD15", "CD45", "CD33"))
    # FL2 records area, so its area channel is used, under the stain name its
    # height channel carries.
    expect_identical(unname(r$markers[["CD45"]]), 5L)
    expect_setequal(r$height_markers, c("CD15", "CD33"))
})

test_that("$PnFEATURE overrides the name suffix, and width is never a marker", {
    r <- resolve(
        nm = c("FSC-A", "SSC-A", "B1", "B1w", "B2"),
        desc = c("", "", "CD3", "CD3", "CD4"),
        features = c("Area", "Area", "Area", "Width", "Height")
    )
    expect_identical(unname(r$markers[["CD3"]]), 3L)
    expect_identical(unname(r$markers[["CD4"]]), 5L)
    expect_length(r$markers, 2L)
})

test_that("scatter and time are never treated as markers on either path", {
    r <- resolve(
        nm = c("FSC-H", "SSC-H", "Time", "FL1-H"),
        desc = c("FSC-Height", "SSC-Height", "Time (51.20 sec.)", "CD15")
    )
    expect_identical(names(r$markers), "CD15")
})

test_that("the singlet gate refuses a ratio of a channel with itself", {
    # FSC-H and FSC-A are then the same column. Their ratio is 1 with a MAD of
    # zero, and every event would be removed.
    ex <- cbind(FSC = c(100, 200, 300, 400), SSC = c(10, 20, 30, 40))
    sc <- c(`FSC-H` = 1L, `FSC-A` = 1L)
    out <- suppressMessages(derive_singlet_band(ex, sc, rep(TRUE, 4L)))
    expect_true(out$skipped)
    expect_true(all(out$mask))

    # Distinct columns still gate normally.
    ex2 <- cbind(
        `FSC-A` = c(100, 200, 300, 400),
        `FSC-H` = c(95, 190, 285, 380)
    )
    sc2 <- c(`FSC-A` = 1L, `FSC-H` = 2L)
    out2 <- suppressMessages(derive_singlet_band(ex2, sc2, rep(TRUE, 4L)))
    expect_false(out2$skipped)
})

test_that("each kept event carries its number in the file, through subsampling", {
    # Labels from another tool index events by their position in the FCS file.
    # The run keeps every k-th event and drops margin events, so the row of the
    # matrix is not that position; file_event is.
    dir <- withr::local_tempdir()
    n <- 300L
    set.seed(11)
    mat <- cbind(
        `FSC-A` = stats::runif(n, 1e4, 2e5),
        `SSC-A` = stats::runif(n, 1e3, 1e5),
        `BV421-A` = seq_len(n) * 10
    ) # value identifies the event
    ff <- flowCore::flowFrame(mat)
    pd <- flowCore::pData(flowCore::parameters(ff))
    pd$desc <- c("FSC - Area", "SSC - Area", "CD3 : BV421 - Area")
    flowCore::pData(flowCore::parameters(ff)) <- pd
    f <- file.path(dir, "s.fcs")
    suppressWarnings(flowCore::write.FCS(ff, f))

    rd <- suppressMessages(read_fcs_resolved(f, max_events = 50L))
    expect_length(rd$file_event, rd$n_events)
    expect_true(all(diff(rd$file_event) > 0))
    col <- rd$marker_cols[["CD3"]]
    # The event's own value says which event of the file it is.
    expect_equal(unname(rd$exprs[, col]), rd$file_event * 10)

    full <- suppressMessages(read_fcs_resolved(f, max_events = 0L))
    expect_equal(
        unname(full$exprs[, full$marker_cols[["CD3"]]]),
        full$file_event * 10
    )
})
