# The helpers that hand the values of a run to its steps.

add_values <- function(a, b, s) a + b + s

test_that("a step gets the values that its arguments name", {
    run <- new_run(list(seed = 1), "a.fcs")
    keep(run, list(a = 1, b = 10, not_used = 5))
    expect_identical(run_step(run, add_values, s = 100), 111)
    # `s` is an argument of the step and not of run_step()
    expect_identical(run_step(run, add_values, b = 2, s = 3), 6)
})

test_that("a value that is NULL counts as made, a missing one stops", {
    run <- new_run(list(), "a.fcs")
    keep(run, list(a = NULL))
    is_empty <- function(a) is.null(a)
    expect_true(run_step(run, is_empty))
    expect_error(
        run_step(run, add_values, s = 1),
        "add_values\\(\\) needs b, which no earlier step made"
    )
})

test_that("a released value leaves the run when the step reads it", {
    run <- new_run(list(), "a.fcs")
    keep(run, list(reads = 1:3))
    left <- NULL
    drop_first <- function(reads) {
        kept <- reads[-1]
        left <<- exists("reads", envir = run, inherits = FALSE)
        kept
    }
    run$reads <- run_step(run, drop_first, release = "reads")
    expect_identical(run$reads, 2:3)
    expect_false(left)
})

test_that("the report names a failed step without its arguments", {
    run <- new_run(list(), "a.fcs")
    fails <- function(opt) stop("no")
    err <- tryCatch(run_step(run, fails), error = identity)
    expect_identical(failing_call(conditionCall(err)), "fails()")
    expect_identical(failing_call(quote(f(x, 2))), "f(x, 2)")
})
