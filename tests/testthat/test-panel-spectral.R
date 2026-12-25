# A synthetic library in AutoSpectral's layout: no AutoSpectral data is used.
fake_library <- function(dir) {
    db <- data.frame(
        fluorophore = c(
            "BUV661",
            "PE-eFluor 610",
            "Alexa Fluor 700",
            "APC",
            "PE"
        ),
        synonym1 = c("", "PE-eF610", "AF700", "", ""),
        synonym2 = "",
        stringsAsFactors = FALSE
    )
    utils::write.csv(
        db,
        file.path(dir, "fluorophore_database.csv"),
        row.names = FALSE
    )
    det <- paste0("CH", 1:6, "-A")
    sp <- rbind(
        BUV661 = c(1, 0.2, 0, 0, 0, 0),
        `Alexa Fluor 700` = c(0, 0, 0, 0.3, 1, 0.4),
        APC = c(0, 0, 0, 1, 0.6, 0.1),
        PE = c(0, 1, 0.5, 0, 0, 0)
    )
    lib <- data.frame(rownames(sp), sp, check.names = FALSE)
    names(lib) <- c("", det)
    utils::write.csv(
        lib,
        file.path(dir, "ID7000_spectral_reference_library.csv"),
        row.names = FALSE
    )
    sp
}

test_that("Sony channel names are read as fluorochromes", {
    db <- data.frame(
        fluorophore = c("RB613", "PE-eFluor 610", "Alexa Fluor 488"),
        synonym1 = c("", "", "AF488"),
        stringsAsFactors = FALSE
    )
    r <- cyRAVEN:::channel_fluorochromes(
        c("[[RB613]]-A", "PE-eFluor610-A", "AF488-A", "X-A"),
        c(
            "CD56 : RB613 - Area",
            "TCR-Vd1 : PE-eFluor610 - Area",
            "TIM-3 : AF488 - Area",
            "CD9 : Odd 1 - Area"
        ),
        db
    )
    expect_equal(
        r$fluorophore[1:3],
        c("RB613", "PE-eFluor 610", "Alexa Fluor 488")
    )
    expect_true(is.na(r$fluorophore[4]))
    expect_equal(r$candidate[4], "Odd 1")
})

test_that("the library is chosen from $CYT and the metrics follow their definitions", {
    d <- withr::local_tempdir()
    sp <- fake_library(d)
    ref <- read_reference_spectra(d, "LE-ID7000E")
    expect_equal(ref$instrument, "ID7000")
    expect_match(
        read_reference_spectra(d, "Aurora")$reason,
        "no reference library"
    )
    r <- panel_spectral_complexity(
        c("BUV661-A", "AF700-A", "APC-A", "PE-eFluor610-A"),
        c("CD14", "CTLA-4", "BTN2A2", "TCR-Vd1"),
        NULL,
        ref
    )
    expect_equal(r$n_matched, 3L)
    expect_equal(r$unmatched$marker, "TCR-Vd1")
    expect_match(r$unmatched$reason, "no ID7000 library spectrum")
    s <- sp[c("BUV661", "Alexa Fluor 700", "APC"), ]
    sim <- (s %*% t(s)) / outer(sqrt(rowSums(s^2)), sqrt(rowSums(s^2)))
    hot <- sqrt(abs(solve(sim))) # invertible here, so ginv = solve
    k <- r$pairs$fluorophore_a == "Alexa Fluor 700" &
        r$pairs$fluorophore_b == "APC" |
        r$pairs$fluorophore_a == "APC" &
            r$pairs$fluorophore_b == "Alexa Fluor 700"
    expect_equal(r$pairs$hotspot[k], round(hot["Alexa Fluor 700", "APC"], 4))
    # the most similar pair leads
    expect_equal(r$pairs$fluorophore_a[1], "Alexa Fluor 700")
    d_s <- svd(s)$d
    expect_equal(r$condition_number, round(max(d_s) / min(d_s), 2))
})

test_that("the pseudo-inverse drops null directions as MASS::ginv does", {
    X <- matrix(c(1, 2, 2, 4), 2) # rank one
    G <- cyRAVEN:::pseudo_inverse(X)
    expect_equal(X %*% G %*% X, X)
    expect_equal(G, t(X) / sum(X^2)) # the rank-one pseudo-inverse
})

test_that("no library, no error: a reason", {
    r <- read_reference_spectra(withr::local_tempdir(), "LE-ID7000E")
    expect_match(r$reason, "fluorophore_database")
    expect_match(
        panel_spectral_complexity("A-A", "X", NULL, r)$reason,
        "fluorophore_database"
    )
})

test_that("flowCore's make.names() channel forms are read too", {
    db <- data.frame(
        fluorophore = c("RB613", "Spark UV 387"),
        synonym1 = "",
        stringsAsFactors = FALSE
    )
    r <- cyRAVEN:::channel_fluorochromes(
        c("X..RB613..A", "SparkUV.387.A"),
        NULL,
        db
    )
    expect_equal(r$fluorophore, c("RB613", "Spark UV 387"))
    expect_equal(r$candidate, c("RB613", "SparkUV.387"))
})

test_that("extracted autofluorescence channels are not listed as unmatched", {
    d <- withr::local_tempdir()
    fake_library(d)
    ref <- read_reference_spectra(d, "LE-ID7000E")
    r <- panel_spectral_complexity(
        c("BUV661-A", "AF700-A", "[AF color 2]-A"),
        c("CD14", "CTLA-4", "AF color 2 - Area"),
        c("CD14 : BUV661 - Area", "CTLA-4 : AF700 - Area", "AF color 2 - Area"),
        ref
    )
    expect_equal(r$n_matched, 2L)
    expect_equal(nrow(r$unmatched), 0L)
})

test_that("the folder named by the environment is used when none is given", {
    skip_if(nzchar(system.file(package = "AutoSpectral")))
    withr::local_envvar(CYRAVEN_REFERENCE_SPECTRA = "")
    expect_match(
        read_reference_spectra(cytometer = "Aurora")$reason,
        "not given"
    )
    d <- withr::local_tempdir()
    withr::local_envvar(CYRAVEN_REFERENCE_SPECTRA = d)
    expect_match(
        read_reference_spectra(cytometer = "Aurora")$reason,
        d,
        fixed = TRUE
    )
})
