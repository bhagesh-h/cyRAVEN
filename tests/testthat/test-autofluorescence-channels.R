# Alexa Fluor stains share the "AF" prefix with extracted autofluorescence
# channels. The names below are Sony ID7000 spellings: $PnN
# "[AF color 2]-A" has $PnS "AF color 2 - Area", while $PnN "AF488-A" and
# "AF700-A" are Alexa Fluor stains.

test_that("extracted autofluorescence channels are recognised in every spelling", {
    af <- c(
        "[AF color 2]-A",
        "[AF color 3] - Area",
        "AF color 2 - Area",
        "AF-A",
        "AF",
        "AF_1",
        "[AF]-A",
        "Autofluorescence",
        "unmixing residual",
        # as flowCore's alter.names writes them, for files without $PnS
        "AF.A",
        "X.AF.color.2..A",
        "X.AF..A"
    )
    expect_true(all(cyRAVEN:::is_autofluorescence_channel(af)))
})

test_that("Alexa Fluor stains are never taken for autofluorescence", {
    stains <- c(
        "AF488-A",
        "AF700-A",
        "AF647",
        "AF 488",
        "AF 700-A",
        "AF.700.A",
        "AF-647-A",
        "Alexa Fluor 700-A",
        "TIM-3",
        "CTLA-4",
        "AF488",
        "CD3"
    )
    expect_false(any(cyRAVEN:::is_autofluorescence_channel(stains)))
})

test_that("the suggested --ignore-channels glob spares Alexa Fluor channels", {
    sym <- c(
        "AF color 2 - Area",
        "[AF color 3] - Area",
        "AF488-A",
        "AF700-A",
        "TIM-3",
        "CTLA-4"
    )
    hit <- cyRAVEN:::ignore_channel_match(sym, "[AF color*")
    expect_equal(sym[hit], "[AF color 3] - Area")
    hit2 <- cyRAVEN:::ignore_channel_match(sym, "*AF color*")
    expect_equal(sym[hit2], c("AF color 2 - Area", "[AF color 3] - Area"))
})

af_file <- function(path, markers = c("CD3 : BV711 - Area"), af = 1L, n = 300) {
    nm <- c(
        "FSC-A",
        "FSC-H",
        "SSC-A",
        "BV711-A",
        sprintf("[AF color %d]-A", seq_len(af)),
        "AF488-A"
    )
    ds <- c(
        NA,
        NA,
        NA,
        markers,
        sprintf("AF color %d - Area", seq_len(af)),
        "TIM-3 : AF488 - Area"
    )
    withr::local_seed(af)
    ex <- matrix(
        round(stats::runif(n * length(nm), 1e3, 9e4)),
        n,
        dimnames = list(NULL, nm)
    )
    ff <- flowCore::flowFrame(ex)
    p <- flowCore::pData(flowCore::parameters(ff))
    p$desc <- ds
    p$range <- 262144
    p$maxRange <- 262143
    flowCore::pData(flowCore::parameters(ff)) <- p
    suppressWarnings(flowCore::write.FCS(ff, path))
    path
}

test_that("autofluorescence channels are set aside and the files stay one panel", {
    d <- withr::local_tempdir()
    a <- suppressMessages(read_fcs_resolved(
        af_file(file.path(d, "a.fcs"), af = 1L),
        "a"
    ))
    b <- suppressMessages(read_fcs_resolved(
        af_file(file.path(d, "b.fcs"), af = 2L),
        "b"
    ))
    expect_setequal(names(a$marker_cols), c("CD3", "TIM-3"))
    expect_identical(names(a$marker_cols), names(b$marker_cols))
    expect_length(a$af_cols, 1L)
    expect_length(b$af_cols, 2L)
    expect_length(
        suppressMessages(fingerprint_panels(list(a = a, b = b)))$panels,
        1L
    )
    # named in the configuration: the user's decision, so it stays a marker
    k <- suppressMessages(read_fcs_resolved(
        file.path(d, "a.fcs"),
        "a",
        keep_af = names(a$af_cols)
    ))
    expect_true(names(a$af_cols) %in% names(k$marker_cols))
})

test_that("AutoSpectral's amount and index channels are both found", {
    # names and descriptions as AutoSpectral 1.9.0 writes them
    d <- withr::local_tempdir()
    nm <- c("FSC-A", "FSC-H", "SSC-A", "BV711-A", "AF-A", "AF Index")
    ds <- c(NA, NA, NA, "CD3", "Autofluorescence", "Autofluorescence Index")
    withr::local_seed(1)
    ex <- matrix(
        round(stats::runif(200 * 6, 1e3, 9e4)),
        200,
        dimnames = list(NULL, nm)
    )
    ex[, 6] <- rep(1:4, 50)
    ff <- flowCore::flowFrame(ex)
    p <- flowCore::pData(flowCore::parameters(ff))
    p$desc <- ds
    flowCore::pData(flowCore::parameters(ff)) <- p
    f <- file.path(d, "a.fcs")
    suppressWarnings(flowCore::write.FCS(ff, f))
    r <- suppressMessages(read_fcs_resolved(f, "a"))
    expect_identical(names(r$marker_cols), "CD3")
    expect_identical(
        names(r$af_cols),
        c("Autofluorescence", "Autofluorescence Index")
    )
    expect_equal(unname(r$exprs[1:4, r$af_cols[[2]]]), 1:4)
    expect_identical(cyRAVEN:::is_af_index(names(r$af_cols)), c(FALSE, TRUE))
})
