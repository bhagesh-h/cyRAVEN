test_that("the banner ends with the installed package's version", {
    b <- cyraven_banner()
    expect_true(length(b) > 20)
    expect_identical(
        trimws(b[length(b)]),
        paste("version", as.character(utils::packageVersion("cyRAVEN")))
    )
})

test_that("the version line follows the version given and stays centred", {
    b <- cyraven_banner("12.3.45")
    last <- b[length(b)]
    expect_identical(trimws(last), "version 12.3.45")
    name <- utils::tail(b[-length(b)][nzchar(trimws(b[-length(b)]))], 6L)
    lo <- min(nchar(name) - nchar(sub("^ +", "", name)))
    mid_name <- (lo + max(nchar(name))) / 2
    start <- nchar(last) - nchar(sub("^ +", "", last))
    expect_lt(abs(start + nchar(trimws(last)) / 2 - mid_name), 1.5)
})

test_that("the banner fits an 80-column terminal and is plain ASCII", {
    b <- cyraven_banner()
    expect_true(all(nchar(b) <= 80))
    expect_false(any(grepl("[^ -~]", b, useBytes = TRUE)))
})
