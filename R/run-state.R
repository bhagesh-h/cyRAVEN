# The state of a run.
#
# The pipeline is a sequence of steps. A step is a function that names the
# values it needs as arguments and returns what it made; it does not see the
# rest of the run. The values are kept in one environment, `run`, and run_step()
# hands them over by name. The order of the steps is in pipeline.R.

# A new run with its options and files.
new_run <- function(opt, fcs) {
    run <- new.env(parent = emptyenv())
    run$opt <- opt
    run$fcs <- fcs
    run$started <- Sys.time()
    run$finished <- FALSE
    run
}

# Calls a step with the values of the run that its arguments name.
#
# `...` are arguments that are not part of the run, such as the sample of a
# loop. `release` names values that the step replaces. They leave the run when
# the step reads them, so that the old and the new matrices are not in memory
# together.
run_step <- function(run, fun, ..., release = character(0)) {
    own <- list(...)
    wanted <- names(formals(fun))
    absent <- setdiff(wanted, c(names(own), ls(run, all.names = TRUE)))
    if (length(absent)) {
        stop(
            "internal error: ",
            deparse(substitute(fun)),
            "() needs ",
            paste(absent, collapse = ", "),
            ", which no earlier step made",
            call. = FALSE
        )
    }
    args <- lapply(stats::setNames(wanted, wanted), function(n) {
        if (n %in% names(own)) {
            call("[[", quote(own), n)
        } else if (n %in% release) {
            call("take", quote(run), n)
        } else {
            call("[[", quote(run), n)
        }
    })
    # The step is called by its name, so that an error message shows the name.
    name <- deparse(substitute(fun))
    frame <- list2env(
        stats::setNames(list(fun), name),
        parent = environment()
    )
    eval(as.call(c(list(as.name(name)), args)), frame)
}

# Adds the values that a step returned to the run.
keep <- function(run, values) {
    list2env(values, envir = run)
    invisible(run)
}

# Reads a value and removes it from the run.
take <- function(run, name) {
    value <- run[[name]]
    rm(list = name, envir = run)
    value
}

# Runs a step that adds to a finished analysis. The tables are written before
# these steps, so an error in one of them is logged and the run goes on.
ext_ok <- function(label, expr) {
    tryCatch(expr, error = function(e) {
        log_msg(
            "  WARNING ",
            label,
            " failed: ",
            conditionMessage(e),
            ", every other output is unaffected"
        )
    })
}
