# A seeded step draws the same numbers every time and gives the caller's random
# stream back, with or without a stream to begin with.

test_that("a seeded step draws what set.seed() would give, then restores the stream", {
    step <- function(seed) {
        local_draws(seed)
        stats::runif(3)
    }
    withr::with_seed(42, expected <- stats::runif(3))
    withr::with_seed(7, {
        before <- .Random.seed
        expect_identical(step(42), expected)
        expect_identical(.Random.seed, before)
    })
})

test_that("the stream is restored when the seeded step fails", {
    withr::with_seed(7, {
        before <- .Random.seed
        expect_error((function() {
            local_draws(1)
            stats::runif(1)
            stop("no")
        })())
        expect_identical(.Random.seed, before)
    })
})

test_that("a session without a stream is left without one", {
    withr::with_preserve_seed({
        if (exists(".Random.seed", globalenv())) {
            rm(".Random.seed", envir = globalenv())
        }
        (function() {
            local_draws(1)
            stats::runif(1)
        })()
        expect_false(exists(".Random.seed", globalenv()))
    })
})

test_that("run_umap() gives the coordinates of its seed and the model keeps no seed", {
    m <- withr::with_seed(
        3,
        matrix(stats::rnorm(1200), 300, dimnames = list(NULL, paste0("M", 1:4)))
    )
    one <- function() {
        withr::with_preserve_seed(
            run_umap(
                m,
                n_neighbors = 10,
                n_epochs = 30,
                seed = 5,
                n_threads = 1,
                ret_model = TRUE
            )
        )
    }
    a <- one()
    expect_identical(a$coords, one()$coords)
    expect_null(a$model$seed)
})
