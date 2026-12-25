# --list-channels
#
# It prints the names to write in the config. On spectral panels $PnS also
# holds the detector and the pulse feature, so the printed names must be those
# that the run uses.

#' Write a small FCS file with a chosen parameter block.
#' @noRd
fcs_with <- function(path, nm, desc, n = 40L) {
    set.seed(3)
    mat <- matrix(
        stats::runif(n * length(nm), 1, 1000),
        nrow = n,
        dimnames = list(NULL, nm)
    )
    ff <- flowCore::flowFrame(mat)
    pd <- flowCore::pData(flowCore::parameters(ff))
    pd$desc <- desc
    flowCore::pData(flowCore::parameters(ff)) <- pd
    suppressWarnings(flowCore::write.FCS(ff, path))
    path
}

test_that("a spectral $PnS resolves to the short marker symbol", {
    dir <- withr::local_tempdir()
    f <- fcs_with(
        file.path(dir, "a.fcs"),
        nm = c("FSC-A", "SSC-A", "SparkUV-387-A", "BUV496-A", "Time"),
        desc = c(
            "FSC - Area",
            "SSC - Area",
            "CD45 : SparkUV-387 - Area",
            "CD19 : BUV496 - Area",
            NA
        )
    )

    res <- capture.output(out <- cyRAVEN:::list_channels(f))

    # The detector and pulse statistic are stripped; the symbol is what a
    # population specification has to name.
    expect_true("CD45" %in% out$symbol)
    expect_true("CD19" %in% out$symbol)
    expect_false(any(grepl(" : ", out$symbol)))

    # a parameter without a description gets the channel name
    expect_true(any(grepl("^Time", out$symbol)))
})

test_that("roles separate markers from scatter and time", {
    dir <- withr::local_tempdir()
    f <- fcs_with(
        file.path(dir, "a.fcs"),
        nm = c("FSC-A", "FSC-H", "SSC-A", "SparkUV-387-A", "Time"),
        desc = c(
            "FSC - Area",
            "FSC - Height",
            "SSC - Area",
            "CD45 : SparkUV-387 - Area",
            NA
        )
    )

    invisible(capture.output(out <- cyRAVEN:::list_channels(f)))

    # Compared by $PnN, because a scatter channel takes its name from $PnS
    # ("FSC - Area" and not "FSC-A"), here and in the run.
    role <- setNames(out$role, out$name)

    expect_match(role[["SparkUV-387-A"]], "^marker")
    expect_match(role[["FSC-A"]], "scatter")
    expect_match(role[["SSC-A"]], "scatter")
    expect_match(role[["Time"]], "acquisition time")

    # Height is not an area channel, so it carries no marker.
    expect_match(role[["FSC-H"]], "scatter")
    expect_equal(out$symbol[out$name == "SparkUV-387-A"], "CD45")
})

test_that("an identical panel across files is reported as identical", {
    dir <- withr::local_tempdir()
    nm <- c("FSC-A", "SSC-A", "SparkUV-387-A", "BUV496-A")
    desc <- c(
        "FSC - Area",
        "SSC - Area",
        "CD45 : SparkUV-387 - Area",
        "CD19 : BUV496 - Area"
    )
    f1 <- fcs_with(file.path(dir, "a.fcs"), nm, desc)
    f2 <- fcs_with(file.path(dir, "b.fcs"), nm, desc)

    msg <- capture.output(
        invisible(cyRAVEN:::list_channels(c(f1, f2))),
        type = "message"
    )
    expect_true(any(grepl("every file carries the same", msg)))
    expect_false(any(grepl("PANEL DIFFERS", msg)))
})

test_that("a panel that differs between files is named, with the missing marker", {
    dir <- withr::local_tempdir()
    f1 <- fcs_with(
        file.path(dir, "a.fcs"),
        nm = c("FSC-A", "SparkUV-387-A", "BUV496-A"),
        desc = c(
            "FSC - Area",
            "CD45 : SparkUV-387 - Area",
            "CD19 : BUV496 - Area"
        )
    )
    # Second file is missing CD19 and carries CD3 instead.
    f2 <- fcs_with(
        file.path(dir, "b.fcs"),
        nm = c("FSC-A", "SparkUV-387-A", "BV711-A"),
        desc = c(
            "FSC - Area",
            "CD45 : SparkUV-387 - Area",
            "CD3 : BV711 - Area"
        )
    )

    msg <- capture.output(
        invisible(cyRAVEN:::list_channels(c(f1, f2))),
        type = "message"
    )
    expect_true(any(grepl("PANEL DIFFERS", msg)))
    expect_true(any(grepl("b\\.fcs", msg)))
    expect_true(any(grepl("missing: CD19", msg)))
    expect_true(any(grepl("extra: CD3", msg)))
})

test_that("an unreadable file does not stop the listing", {
    dir <- withr::local_tempdir()
    f1 <- fcs_with(
        file.path(dir, "a.fcs"),
        nm = c("FSC-A", "SparkUV-387-A"),
        desc = c("FSC - Area", "CD45 : SparkUV-387 - Area")
    )
    bad <- file.path(dir, "broken.fcs")
    writeLines("not an FCS file", bad)

    msg <- capture.output(
        invisible(cyRAVEN:::list_channels(c(f1, bad))),
        type = "message"
    )
    expect_true(any(grepl("CD45", msg)))
    expect_true(any(grepl("unreadable header", msg)))
})

test_that("the listing applies --ignore-channels and --panel-optional-markers", {
    dir <- withr::local_tempdir()
    base_nm <- c("FSC-A", "SparkUV-387-A", "BUV496-A")
    base_ds <- c(
        "FSC - Area",
        "CD45 : SparkUV-387 - Area",
        "CD19 : BUV496 - Area"
    )
    # a: an extra autofluorescence channel; b: an extra minority marker
    f1 <- fcs_with(
        file.path(dir, "a.fcs"),
        c(base_nm, "AF-A"),
        c(base_ds, "AF")
    )
    f2 <- fcs_with(
        file.path(dir, "b.fcs"),
        c(base_nm, "BV711-A"),
        c(base_ds, "CD3 : BV711 - Area")
    )
    f3 <- fcs_with(file.path(dir, "c.fcs"), base_nm, base_ds)
    fs <- c(f1, f2, f3)
    raw <- capture.output(
        invisible(cyRAVEN:::list_channels(fs)),
        type = "message"
    )
    expect_true(any(grepl("PANEL DIFFERS", raw)))
    # the suggested fix, applied, merges the files into one panel
    msg <- capture.output(
        invisible(cyRAVEN:::list_channels(
            fs,
            ignore = "AF",
            optional = "CD3"
        )),
        type = "message"
    )
    # the autofluorescence channel alone never split them
    expect_true(any(grepl("panels: 2 from the files as they are; 1 with", msg)))
    expect_true(any(grepl("once the options are applied: one panel", msg)))
    expect_false(any(grepl("PANEL DIFFERS", msg)))
    # the reference file's ignored channel is labelled so
    out <- NULL
    invisible(capture.output(
        out <- cyRAVEN:::list_channels(fs, ignore = "AF"),
        type = "message"
    ))
    expect_identical(
        out$role[out$symbol == "AF"],
        "ignored, autofluorescence, not a stain"
    )
    # ignoring alone leaves the minority marker as the difference
    one <- capture.output(
        invisible(cyRAVEN:::list_channels(fs, ignore = "AF")),
        type = "message"
    )
    expect_true(any(grepl("extra: CD3", one)))
})

test_that("a channel without a marker name is listed by the name the run uses", {
    ff <- flowCore::flowFrame(matrix(
        stats::runif(400, 1, 1e4),
        100,
        dimnames = list(
            NULL,
            c("FSC-A", "SSC-A", "CD3 APC-H7 FLR-A", "CD4 PE-A")
        )
    ))
    f <- tempfile(fileext = ".fcs")
    suppressWarnings(flowCore::write.FCS(ff, f))
    utils::capture.output(r <- suppressMessages(list_channels(f)))
    expect_setequal(
        r$symbol[startsWith(r$role, "marker")],
        names(suppressMessages(read_fcs_resolved(f))$marker_cols)
    )
})
