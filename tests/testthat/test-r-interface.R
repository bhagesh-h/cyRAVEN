# run_cyraven() called with R objects, and its results as an R object.

quiet <- function(expr) {
    utils::capture.output(v <- suppressMessages(expr))
    v
}

test_that("the returned object holds the tables on disk", {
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
    expect_s4_class(by_name, "SummarizedExperiment")

    # the object holds what the table on disk holds
    out <- S4Vectors::metadata(by_name)$outdir
    freq <- utils::read.csv(file.path(
        out,
        "04_populations/csv/population_frequencies.csv"
    ))
    n <- SummarizedExperiment::assay(by_name, "counts")
    expect_equal(n[cbind(freq$population, freq$sample_id)], freq$count)
    pct <- SummarizedExperiment::assay(by_name, "percent")
    cd <- SummarizedExperiment::colData(by_name)
    expect_equal(unname(sweep(n, 2, cd$n_cd45, "/")) * 100, unname(pct))
    expect_identical(cd$cohort, utils::read.csv(p$samples)$cohort)
    expect_identical(read_results(out, samples = p$samples), by_name)
})

test_that("transformed values in a flowSet are refused", {
    p <- simulate_cohort(withr::local_tempdir(), n_donors = 2L, n_cells = 300L)
    fs <- flowCore::read.flowSet(
        list.files(p$fcs, full.names = TRUE),
        transformation = FALSE,
        truncate_max_range = FALSE
    )
    tr <- flowCore::transform(
        fs,
        flowCore::transformList("BV785-A", function(x) asinh(x / 150))
    )
    one <- tr[, c("FSC-A", "SSC-A", "BV785-A")]
    expect_error(run_cyraven(one, config = p$config), "look transformed")
})

test_that("a spillover matrix in a flowSet is still there for the pipeline", {
    set.seed(13)
    p <- simulate_cohort(withr::local_tempdir(), n_donors = 2L, n_cells = 300L)
    fs <- flowCore::read.flowSet(
        list.files(p$fcs, full.names = TRUE),
        transformation = FALSE,
        truncate_max_range = FALSE
    )
    m <- matrix(
        c(1, 0.1, 0.05, 1),
        2,
        dimnames = list(NULL, c("FITC-A", "PE-A"))
    )
    l <- lapply(flowCore::sampleNames(fs), function(s) {
        ff <- fs[[s]]
        flowCore::keyword(ff)[["SPILL"]] <- m
        ff
    })
    names(l) <- flowCore::sampleNames(fs)
    w <- write_flowset(methods::as(l, "flowSet"), withr::local_tempdir())
    back <- flowCore::read.FCS(
        file.path(w$dir, w$samples$file[1]),
        transformation = FALSE
    )
    sp <- Filter(Negate(is.null), flowCore::spillover(back))[[1]]
    expect_equal(unname(sp), unname(m), tolerance = 1e-6)
})

test_that("mistakes in the call are named", {
    expect_error(
        run_cyraven(tempdir(), group_colum = "cohort"),
        "did you mean group_column"
    )
    expect_error(run_cyraven(tempdir(), "x.csv"), "name every option")
    expect_error(run_cyraven(1:3), "not an object of class integer")
    expect_error(read_results(withr::local_tempdir()), "no population table")
    expect_error(read_results("no such folder"), "results folder")
})

test_that("vectors become the comma lists of the command line", {
    o <- prepare_run_input(
        c("a,1.fcs", "b.fcs"),
        list(clinical_columns = c("bmi", "crp"))
    )
    expect_identical(o$files, c("a,1.fcs", "b.fcs"))
    expect_identical(o$clinical_columns, "bmi,crp")
    expect_true(
        startsWith(o$outdir, tempdir()) ||
            startsWith(basename(o$outdir), "cyraven_results_")
    )
    expect_null(quiet(run_cyraven(list(
        write_template = withr::local_tempfile()
    ))))
})

test_that("options have the names of the command line, and two threads are the default", {
    o <- prepare_run_input("a.fcs", list(cluster = TRUE, check = TRUE))
    expect_true(o$unsupervised)
    expect_true(o$check_only)
    expect_true(
        prepare_run_input(
            list(files = "a.fcs", check = TRUE),
            list()
        )$check_only
    )
    expect_true(prepare_run_input("a.fcs", list(check_only = TRUE))$check_only)
    expect_identical(o$threads, 2L)
    expect_identical(prepare_run_input("a.fcs", list(threads = 0))$threads, 0)
    expect_identical(n_cores(3), 3L)
    expect_gte(n_cores(0), 1L)
    expect_gte(n_cores(NULL), 1L)
})
