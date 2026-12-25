# The R side of a run: R objects as input, and the results as an R object.
#
# The pipeline reads files, because a cohort is often larger than the memory.
# prepare_run_input() writes the R objects of a call to temporary files, so both
# kinds of input take the same way through the pipeline.

#' Options of a call from R
#'
#' Merges the arguments of [run_cyraven()] into one option list.
#'
#' @param x a named list of options, a `flowSet`, a folder, file names, or
#'   `NULL`.
#' @param dots the named arguments of the call.
#' @return A named list of options, as the command line would give it.
#' @keywords internal
prepare_run_input <- function(x, dots) {
    if (length(dots) && (is.null(names(dots)) || any(!nzchar(names(dots))))) {
        stop(
            "name every option, for example run_cyraven(files, outdir = ",
            "\"results\")",
            call. = FALSE
        )
    }
    # Five options have another name inside the package than on the command
    # line, for example --cluster. Both names work here.
    ol <- build_option_list()
    known <- vapply(ol, function(o) o@dest, character(1))
    flag <- gsub(
        "-",
        "_",
        sub("^--", "", vapply(ol, function(o) o@long_flag, character(1)))
    )
    own_name <- function(l) {
        i <- match(names(l), flag)
        names(l)[!is.na(i)] <- known[i[!is.na(i)]]
        l
    }
    dots <- own_name(dots)
    bad <- setdiff(names(dots), known)
    if (length(bad)) {
        near <- lapply(bad, function(b) {
            agrep(b, flag, value = TRUE, max.distance = 0.2)
        })
        stop(
            "unknown option(s): ",
            paste0(
                bad,
                ifelse(
                    lengths(near) > 0L,
                    paste0(
                        " (did you mean ",
                        vapply(
                            near,
                            function(n) {
                                paste(utils::head(n, 3), collapse = ", ")
                            },
                            character(1)
                        ),
                        "?)"
                    ),
                    ""
                ),
                collapse = "; "
            ),
            ". The article \"Inputs and options\" lists them all.",
            call. = FALSE
        )
    }
    tmp <- tempfile("cyraven_input_")
    scratch <- function(name) {
        dir.create(tmp, showWarnings = FALSE)
        file.path(tmp, name)
    }

    if (methods::is(x, "flowSet")) {
        fs <- write_flowset(x, scratch("fcs"))
        opt <- list(dir = fs$dir)
        if (is.null(dots$samples) && ncol(fs$samples) > 2L) {
            opt$samples <- fs$samples
        }
    } else if (is.character(x)) {
        opt <- if (length(x) == 1L && dir.exists(x)) {
            list(dir = x)
        } else {
            list(files = x)
        }
    } else if (is.null(x) || (is.list(x) && !is.data.frame(x))) {
        opt <- own_name(as.list(x))
    } else {
        stop(
            "the first argument must be a folder, FCS file names, a flowSet ",
            "or a list of options, not an object of class ",
            class(x)[1],
            call. = FALSE
        )
    }
    opt <- utils::modifyList(opt, dots)

    if (is.data.frame(opt$samples)) {
        f <- scratch("samples.csv")
        utils::write.csv(opt$samples, f, row.names = FALSE, na = "")
        opt$samples <- f
    }
    if (is.list(opt$config)) {
        f <- scratch("config.yaml")
        yaml::write_yaml(opt$config, f)
        opt$config <- f
    }
    # The options are those of the command line, where several values are
    # written with commas. File names stay a vector, because a name can hold a
    # comma.
    for (n in setdiff(names(opt), "files")) {
        if (is.character(opt[[n]]) && length(opt[[n]]) > 1L) {
            opt[[n]] <- paste(opt[[n]], collapse = ",")
        }
    }
    # A call from R writes to a folder of its own unless one is named. The
    # command line always names one, `results` by default.
    if (is.null(opt$outdir)) {
        opt$outdir <- tempfile("cyraven_results_")
    }
    # Two threads from R unless the call says otherwise. The command line always
    # gives a number, 0 (all cores) by default.
    if (is.null(opt$threads)) {
        opt$threads <- 2L
    }
    opt
}

#' Write a flowSet as FCS files
#'
#' @param fs a `flowSet` with untransformed values.
#' @param dir folder to write into.
#' @return A list with `dir` and `samples`, a data frame with the file name, the
#'   sample name and the phenotype data of the `flowSet`.
#' @keywords internal
write_flowset <- function(fs, dir) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    id <- flowCore::sampleNames(fs)
    stem <- sub("[.]fcs$", "", basename(id), ignore.case = TRUE)
    file <- paste0(make.unique(gsub("[^A-Za-z0-9._ -]", "_", stem)), ".fcs")
    for (i in seq_along(id)) {
        ff <- fs[[i]]
        fluor <- !is.na(flowCore::pData(flowCore::parameters(ff))$desc)
        top <- suppressWarnings(max(
            flowCore::exprs(ff)[, fluor, drop = FALSE],
            na.rm = TRUE
        ))
        if (is.finite(top) && top < 20) {
            stop(
                "the values of sample ",
                id[i],
                " look transformed (largest marker value ",
                signif(top, 3),
                "). cyRAVEN transforms the data itself; read the files with ",
                "read.flowSet(..., transformation = FALSE)",
                call. = FALSE
            )
        }
        flowCore::write.FCS(ff, file.path(dir, file[i]))
    }
    ph <- flowCore::pData(fs)
    ph <- ph[, setdiff(names(ph), c("name", "file", "sample_id")), drop = FALSE]
    list(
        dir = dir,
        samples = data.frame(
            file = file,
            sample_id = stem,
            ph,
            check.names = FALSE,
            row.names = NULL,
            stringsAsFactors = FALSE
        )
    )
}

#' Read the results of a run into R
#'
#' Reads the population table of a results folder into a `SummarizedExperiment`
#' with one row per population and one column per sample. The folder can come
#' from [run_cyraven()], from the command line or from the container.
#'
#' The counts can be passed on to packages that test counts per population, such
#' as `edgeR` or `diffcyt`. `colData(x)$n_cd45` is the number of CD45+ cells of
#' each sample, which the percentages refer to.
#'
#' @param outdir the results folder of a run.
#' @param samples optional sample sheet (a CSV file or a data frame). Its
#'   columns are added to the `colData`.
#' @return A [SummarizedExperiment::SummarizedExperiment] with
#'   * the assays `counts` (cells per population), `percent` (percentage of the
#'     CD45+ cells) and `uncertainty` (standard uncertainty of the percentage
#'     from the cuts and the counts, in percentage points; `NA` if it was not
#'     estimated)
#'   * `colData`: panel, quality verdict (`qc_status`), number of CD45+ cells,
#'     and the columns of `samples`
#'   * `metadata`: `outdir`, `report` (the path of `report.html`), and the
#'     tables `thresholds` and `group_tests` where the run wrote them
#'
#'   A value is `NA` where the panel of a sample cannot score the population.
#' @seealso [as_sce()] for the single cells.
#' @examples
#' set.seed(1)
#' paths <- simulate_cohort(tempfile("cohort"), n_donors = 4, n_cells = 500)
#' res <- run_cyraven(
#'     paths$fcs,
#'     samples = paths$samples,
#'     config = paths$config,
#'     no_uncertainty = TRUE,
#'     threads = 1
#' )
#' res
#' round(SummarizedExperiment::assay(res, "percent"), 1)
#'
#' # the same from the folder
#' read_results(S4Vectors::metadata(res)$outdir, samples = paths$samples)
#' @export
read_results <- function(outdir, samples = NULL) {
    if (!is.character(outdir) || length(outdir) != 1L || !dir.exists(outdir)) {
        stop("`outdir` must be the results folder of a run", call. = FALSE)
    }
    tab <- function(step, name) {
        f <- file.path(outdir, step, "csv", name)
        if (file.exists(f)) {
            utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
        }
    }
    freq <- tab("04_populations", "population_frequencies.csv")
    if (is.null(freq)) {
        stop(
            "no population table in ",
            outdir,
            ": the run did not score populations or did not finish",
            call. = FALSE
        )
    }
    ids <- unique(as.character(freq$sample_id))
    pops <- unique(freq$population)
    at <- cbind(match(freq$population, pops), match(freq$sample_id, ids))
    wide <- function(v) {
        m <- matrix(
            NA_real_,
            length(pops),
            length(ids),
            dimnames = list(pops, ids)
        )
        if (!is.null(v)) {
            m[at] <- as.numeric(v)
        }
        m
    }
    first <- match(ids, freq$sample_id)
    cd <- data.frame(
        sample_id = ids,
        panel = freq$panel[first],
        is_control = freq$is_control[first],
        qc_status = freq$qc_status[first],
        stringsAsFactors = FALSE
    )
    gates <- tab("02_gating", "gate_counts.csv")
    gates <- gates[gates$gate == "cd45_pos", ]
    cd$n_cd45 <- gates$count[match(ids, gates$sample_id)]

    if (is.character(samples)) {
        samples <- read_plain_sheet(samples)
    }
    if (is.data.frame(samples)) {
        # The sheet is keyed by the file; staining_qc.csv has the file of each
        # sample.
        qc <- tab("03_qc", "staining_qc.csv")
        row <- match(
            qc$file[match(ids, qc$sample_id)],
            basename(as.character(samples$file))
        )
        more <- samples[row, setdiff(names(samples), names(cd)), drop = FALSE]
        cd <- cbind(cd, more)
    }
    report <- file.path(outdir, "report.html")
    md <- list(
        outdir = normalizePath(outdir),
        report = if (file.exists(report)) normalizePath(report),
        thresholds = tab("02_gating", "thresholds_used.csv"),
        group_tests = tab("08_statistics", "group_comparison_stats.csv")
    )
    SummarizedExperiment::SummarizedExperiment(
        assays = list(
            counts = wide(freq$count),
            percent = wide(freq$pct_of_cd45_pos),
            uncertainty = wide(freq$u_total_pct_points)
        ),
        colData = S4Vectors::DataFrame(
            cd,
            row.names = ids,
            check.names = FALSE
        ),
        metadata = md[!vapply(md, is.null, logical(1))]
    )
}

# A sample sheet as a plain table: read_samplesheet() divides it into the parts
# the pipeline needs, and this keeps it as the user wrote it.
read_plain_sheet <- function(path) {
    first <- readLines(path, n = 1L, warn = FALSE)
    sep <- if (grepl("[.](tsv|tab)$", path, ignore.case = TRUE)) {
        "\t"
    } else if (
        lengths(regmatches(first, gregexpr(";", first))) >
            lengths(regmatches(first, gregexpr(",", first)))
    ) {
        ";"
    } else {
        ","
    }
    utils::read.csv(
        path,
        sep = sep,
        stringsAsFactors = FALSE,
        check.names = FALSE,
        na.strings = c("", "NA")
    )
}
