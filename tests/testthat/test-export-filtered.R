# A small file with a spillover matrix, 20 saturated events and values no
# 32-bit float rounds, so a written subset can be compared bit for bit.
fcs_fixture <- function(path, n = 600, spill = TRUE) {
    withr::local_seed(5)
    ex <- cbind(
        `FSC-A` = round(stats::runif(n, 5e4, 2e5)),
        `FSC-H` = round(stats::runif(n, 5e4, 2e5)),
        `SSC-A` = round(stats::runif(n, 1e4, 9e4)),
        `FITC-A` = round(stats::rlnorm(n, 7, 1)),
        `PE-A` = round(stats::rlnorm(n, 7, 1))
    )
    ex[seq(5, 100, by = 5), "FITC-A"] <- 262143
    ff <- flowCore::flowFrame(ex)
    p <- flowCore::pData(flowCore::parameters(ff))
    p$desc <- c(NA, NA, NA, "CD45", "CD3")
    p$range <- 262144
    p$maxRange <- 262143
    flowCore::pData(flowCore::parameters(ff)) <- p
    kw <- list(
        `$DATE` = "01-MAR-2024",
        `$ORIGINALITY` = "Original",
        NOTE = "kept"
    )
    if (spill) {
        sp <- matrix(
            c(1, 0.2, 0, 1),
            2,
            byrow = TRUE,
            dimnames = list(NULL, c("FITC-A", "PE-A"))
        )
        kw[["$SPILLOVER"]] <- sp
    }
    for (k in names(kw)) {
        flowCore::keyword(ff)[[k]] <- kw[[k]]
    }
    suppressWarnings(flowCore::write.FCS(ff, path))
    path
}
back <- function(f) {
    flowCore::read.FCS(f, transformation = FALSE, truncate_max_range = FALSE)
}
run_state <- function(f, max_events = 0L) {
    rd <- suppressMessages(read_fcs_resolved(
        f,
        sample_id = "S 1",
        max_events = max_events
    ))
    x <- suppressMessages(maybe_compensate(rd$exprs, rd$keywords))
    rd$compensation <- attr(x, "compensation")
    attr(x, "compensation") <- attr(x, "spillover") <- NULL
    rd$exprs <- x
    n <- nrow(rd$exprs)
    m <- list(all_events = rep(TRUE, n), leukocytes = rd$exprs[, "FSC.A"] > 8e4)
    m$single_cells <- m$leukocytes & rd$exprs[, "FSC.H"] > 7e4
    m$live_cells <- m$single_cells
    m$cd45_pos <- m$live_cells & rd$exprs[, "FITC.A"] > 800
    list(
        reads = list(`S 1` = rd),
        gates = list(`S 1` = list(masks = m)),
        pops = list(
            `S 1` = list(
                scored = list(
                    masks = list(
                        `CD3 T cells` = m$cd45_pos & rd$exprs[, "PE.A"] > 800,
                        Nothing = rep(FALSE, n)
                    )
                )
            )
        ),
        n = n
    )
}

test_that("the steps requested are parsed and an unknown one stops", {
    p <- cyRAVEN:::parse_filter_steps
    expect_null(p(NULL))
    expect_null(p(" "))
    expect_null(p("none"))
    expect_error(p("none,cd45"), "unknown step")
    opt <- optparse::parse_args(
        optparse::OptionParser(option_list = cyRAVEN:::build_option_list()),
        args = character(0)
    )
    expect_identical(p(opt$export_filtered_fcs)$steps, "cd45")
    expect_false(p(opt$export_filtered_fcs)$populations)
    expect_identical(p("cd45, margins")$steps, c("margins", "cd45"))
    expect_false(p("cd45")$populations)
    expect_true(p("all")$populations)
    expect_error(p("doublets"), "unknown step")
})

test_that("each step's file holds exactly the original rows that passed it", {
    d <- withr::local_tempdir()
    f <- fcs_fixture(file.path(d, "a.fcs"))
    s <- run_state(f)
    ix <- suppressMessages(export_filtered_fcs(
        s$reads,
        s$gates,
        s$pops,
        c(`S 1` = f),
        file.path(d, "o"),
        cyRAVEN:::parse_filter_steps("all")
    ))
    orig <- flowCore::exprs(back(f))
    m <- s$gates[[1]]$masks
    fe <- s$reads[[1]]$file_event
    expect_identical(s$n, 580L) # 20 saturated events removed
    want <- list(
        `01_margins` = fe,
        `03_leukocytes` = fe[m$leukocytes],
        `04_singlets` = fe[m$single_cells],
        `06_cd45` = fe[m$cd45_pos],
        pop_CD3_T_cells = fe[s$pops[[1]]$scored$masks[["CD3 T cells"]]]
    )
    for (st in names(want)) {
        w <- back(file.path(d, "o", st, "S_1.fcs"))
        expect_identical(
            unname(flowCore::exprs(w)[,]),
            unname(orig[want[[st]], ]),
            info = st
        )
        k <- flowCore::keyword(w)
        expect_identical(k$CYRAVEN_STEP, st)
        expect_identical(k$NOTE, "kept")
        expect_null(k[["$ORIGINALITY"]]) # no longer the original
        expect_equal(unname(k[["$SPILLOVER"]]), matrix(c(1, 0, 0.2, 1), 2))
        expect_identical(
            as.character(flowCore::pData(flowCore::parameters(w))$desc[4:5]),
            c("CD45", "CD3")
        )
    }
    # no events: in the index with the reason, and no file
    none <- ix[ix$population %in% "Nothing", ]
    expect_match(none$note, "no events")
    expect_true(is.na(none$file))
    expect_false(dir.exists(file.path(d, "o", "pop_Nothing")))
    # no acquisition step unless events were removed for it
    expect_false("02_acquisition_qc" %in% ix$step)
    chain <- ix[is.na(ix$population), ]
    expect_identical(chain$events_before[-1], chain$events[-nrow(chain)])
})

test_that("event_filter.csv.gz names the first step that removed each event", {
    d <- withr::local_tempdir()
    f <- fcs_fixture(file.path(d, "a.fcs"))
    s <- run_state(f)
    suppressMessages(export_filtered_fcs(
        s$reads,
        s$gates,
        s$pops,
        c(`S 1` = f),
        file.path(d, "o")
    ))
    e <- utils::read.csv(file.path(d, "o", "event_filter.csv.gz"))
    expect_identical(e$file_event, 1:600)
    expect_identical(
        which(e$removed_at == "01_margins"),
        as.integer(seq(5, 100, by = 5))
    )
    m <- s$gates[[1]]$masks
    fe <- s$reads[[1]]$file_event
    expect_identical(
        e$file_event[e$removed_at == "03_leukocytes"],
        fe[!m$leukocytes]
    )
    expect_identical(e$file_event[e$removed_at == "kept"], fe[m$cd45_pos])
    # only the step asked for is written; the others are still counted
    expect_identical(
        list.dirs(file.path(d, "o"), recursive = FALSE, full.names = FALSE),
        "06_cd45"
    )
})

test_that("several samples share one index and one readable event table", {
    d <- withr::local_tempdir()
    a <- run_state(fcs_fixture(file.path(d, "a.fcs")))
    b <- run_state(fcs_fixture(file.path(d, "b.fcs"), n = 400, spill = FALSE))
    nm <- function(x) stats::setNames(x, c("A", "B, 2"))
    ix <- suppressMessages(export_filtered_fcs(
        nm(c(a$reads, b$reads)),
        nm(c(a$gates, b$gates)),
        nm(c(a$pops, b$pops)),
        nm(file.path(d, c("a.fcs", "b.fcs"))),
        file.path(d, "o")
    ))
    e <- utils::read.csv(file.path(d, "o", "event_filter.csv.gz"))
    expect_identical(
        as.integer(table(e$sample_id)[c("A", "B, 2")]),
        c(600L, 400L)
    )
    expect_identical(
        sum(e$removed_at == "kept"),
        sum(ix$events[ix$step == "06_cd45"])
    )
    expect_setequal(
        list.files(file.path(d, "o", "06_cd45")),
        c("A.fcs", "B_2.fcs")
    )
})

test_that("events removed for acquisition stability are their own step", {
    d <- withr::local_tempdir()
    f <- fcs_fixture(file.path(d, "a.fcs"))
    s <- run_state(f)
    rd <- s$reads[[1]]
    keep <- rep(TRUE, s$n)
    keep[200:260] <- FALSE
    rd$file_event <- rd$file_event[keep]
    rd$exprs <- rd$exprs[keep, ]
    g <- list(masks = lapply(s$gates[[1]]$masks, function(m) m[keep]))
    p <- list(
        scored = list(
            masks = lapply(s$pops[[1]]$scored$masks, function(m) m[keep])
        )
    )
    ix <- suppressMessages(export_filtered_fcs(
        list(`S 1` = rd),
        list(`S 1` = g),
        list(`S 1` = p),
        c(`S 1` = f),
        file.path(d, "o"),
        cyRAVEN:::parse_filter_steps("acquisition"),
        acquisition = TRUE
    ))
    expect_identical(ix$events[ix$step == "02_acquisition_qc"], 519L)
    e <- utils::read.csv(file.path(d, "o", "event_filter.csv.gz"))
    expect_identical(sum(e$removed_at == "02_acquisition_qc"), 61L)
})

test_that("compensated values equal the run's and leave no matrix to apply twice", {
    d <- withr::local_tempdir()
    f <- fcs_fixture(file.path(d, "a.fcs"))
    s <- run_state(f)
    suppressMessages(export_filtered_fcs(
        s$reads,
        s$gates,
        s$pops,
        c(`S 1` = f),
        file.path(d, "o"),
        values = "compensated"
    ))
    w <- back(file.path(d, "o", "06_cd45", "S_1.fcs"))
    rd <- s$reads[[1]]
    m <- s$gates[[1]]$masks$cd45_pos
    expect_equal(
        unname(flowCore::exprs(w)[,]),
        unname(rd$exprs[m, ]),
        tolerance = 1e-6
    )
    k <- flowCore::keyword(w)
    expect_false(any(c("$SPILLOVER", "SPILL", "spillover") %in% names(k)))
    expect_match(k$CYRAVEN_COMPENSATION, "^compensated")
    # reading it again must not compensate a second time
    again <- suppressMessages(read_fcs_resolved(file.path(
        d,
        "o",
        "06_cd45",
        "S_1.fcs"
    )))
    expect_match(
        attr(
            suppressMessages(maybe_compensate(again$exprs, again$keywords)),
            "compensation"
        ),
        "^unknown"
    )
})

test_that("a subsampled read exports only the events that were read", {
    d <- withr::local_tempdir()
    f <- fcs_fixture(file.path(d, "a.fcs"))
    s <- run_state(f, max_events = 100L)
    ix <- suppressMessages(export_filtered_fcs(
        s$reads,
        s$gates,
        s$pops,
        c(`S 1` = f),
        file.path(d, "o"),
        cyRAVEN:::parse_filter_steps("margins")
    ))
    expect_identical(ix$events_before[1], 100L)
    w <- back(file.path(d, "o", "01_margins", "S_1.fcs"))
    expect_identical(
        unname(flowCore::exprs(w)[,]),
        unname(flowCore::exprs(back(f))[s$reads[[1]]$file_event, ])
    )
    expect_identical(
        nrow(utils::read.csv(file.path(d, "o", "event_filter.csv.gz"))),
        100L
    )
})

test_that("integer channels on a log scale are written linear", {
    # flowCore's FACSCalibur example: integers, $PnE "4,0" on the fluorescences.
    f <- system.file("extdata", "0877408774.B08", package = "flowCore")
    skip_if(!nzchar(f))
    d <- withr::local_tempdir()
    src <- cyRAVEN:::filtered_source_frame(f)
    expect_gt(src$linearised, 0L)
    cyRAVEN:::write_filtered_fcs(src$ff, 1:500, file.path(d, "x.fcs"))
    lin <- suppressWarnings(flowCore::read.FCS(
        f,
        transformation = "linearize",
        truncate_max_range = FALSE
    ))
    w <- back(file.path(d, "x.fcs"))
    expect_equal(
        unname(flowCore::exprs(w)[,]),
        unname(flowCore::exprs(lin)[1:500, ]),
        tolerance = 1e-6
    )
    k <- flowCore::keyword(w)
    expect_true(all(unlist(k[grepl("^\\$P[0-9]+E$", names(k))]) == "0,0"))
    # and cyRAVEN reads it as linear, not as log declared on floats
    expect_false(any(grepl(
        "log",
        read_fcs_resolved(file.path(d, "x.fcs"))$channel_scale$stored
    )))
})

test_that("a second run removes the files of the first and nothing else", {
    d <- withr::local_tempdir()
    o <- file.path(d, "o")
    f <- fcs_fixture(file.path(d, "a.fcs"))
    s <- run_state(f)
    go <- function(steps) {
        suppressMessages(export_filtered_fcs(
            s$reads,
            s$gates,
            s$pops,
            c(`S 1` = f),
            o,
            cyRAVEN:::parse_filter_steps(steps)
        ))
    }
    go("all")
    writeLines("mine", file.path(o, "03_leukocytes", "notes.txt"))
    go("cd45")
    expect_identical(
        list.files(o, "[.]fcs$", recursive = TRUE),
        "06_cd45/S_1.fcs"
    )
    expect_false(dir.exists(file.path(o, "01_margins")))
    expect_true(file.exists(file.path(o, "03_leukocytes", "notes.txt")))
})

test_that("the files of an earlier run are not read as further samples", {
    d <- withr::local_tempdir()
    put <- function(...) {
        p <- file.path(d, ...)
        dir.create(dirname(p), FALSE, TRUE)
        file.create(p)
        p
    }
    put("raw", "a.fcs")
    # the user's own folder: no manifest beside it
    put("filtered_fcs", "kept.fcs")
    put("results", "run_manifest.txt")
    put("results", "filtered_fcs", "06_cd45", "a.fcs")
    put("results", "catalyst", "panel_1", "fcs", "a.fcs")
    put("results", "flowjo", "_ALL_SAMPLES.fcs")
    found <- function(dir) {
        suppressMessages(cyRAVEN:::resolve_input_files(list(
            dir = dir,
            recursive = TRUE
        )))
    }
    for (x in c(d, paste0(d, "/"))) {
        expect_setequal(basename(found(x)), c("a.fcs", "kept.fcs"))
    }
    expect_length(found(d), 2L)
    # the folder given in the option is read
    expect_length(found(file.path(d, "results", "filtered_fcs", "06_cd45")), 1L)
    # results written into the data folder itself
    put("run_manifest.txt")
    expect_length(found(d), 1L)
})
