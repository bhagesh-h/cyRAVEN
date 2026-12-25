# run_cyraven() gives one result for every form of the same input.

quiet <- function(expr) {
    utils::capture.output(v <- suppressMessages(expr))
    v
}

test_that("named options, a list of options and R objects give the same result", {
    set.seed(11)
    p <- simulate_cohort(withr::local_tempdir(), n_donors = 4L, n_cells = 600L)
    opts <- list(
        no_uncertainty = TRUE,
        no_report = TRUE,
        no_session = TRUE,
        threads = 1L
    )
    run <- function(...) quiet(do.call(run_cyraven, c(list(...), opts)))

    by_name <- run(p$fcs, samples = p$samples, config = p$config)
    by_list <- quiet(run_cyraven(c(
        list(
            dir = p$fcs,
            samples = p$samples,
            config = p$config,
            outdir = withr::local_tempdir()
        ),
        opts
    )))
    files <- list.files(p$fcs, full.names = TRUE)
    by_object <- run(
        files,
        samples = utils::read.csv(p$samples),
        config = yaml::read_yaml(p$config)
    )
    for (other in list(by_list, by_object)) {
        expect_identical(
            SummarizedExperiment::assays(other),
            SummarizedExperiment::assays(by_name)
        )
    }
})

test_that("a flowSet gives the same counts as its files", {
    set.seed(12)
    p <- simulate_cohort(withr::local_tempdir(), n_donors = 4L, n_cells = 600L)
    fs <- flowCore::read.flowSet(
        list.files(p$fcs, full.names = TRUE),
        transformation = FALSE,
        truncate_max_range = FALSE
    )
    sheet <- utils::read.csv(p$samples)
    flowCore::pData(fs)$cohort <- sheet$cohort
    args <- list(
        config = p$config,
        no_uncertainty = TRUE,
        no_report = TRUE,
        no_session = TRUE,
        threads = 1L
    )
    a <- quiet(do.call(run_cyraven, c(list(fs), args)))
    b <- quiet(do.call(run_cyraven, c(list(p$fcs, samples = p$samples), args)))
    expect_equal(
        SummarizedExperiment::assay(a, "counts"),
        SummarizedExperiment::assay(b, "counts")
    )
    # the phenotype data became the sample sheet
    expect_identical(a$cohort, sheet$cohort)
})
