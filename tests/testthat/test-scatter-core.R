# =============================================================================
# Beads or cells
# =============================================================================

test_that("a bead-like scatter core is flagged and a cell one is not", {
    # M2. Cells: broad FSC/SSC; beads: a tight spot.
    withr::local_seed(5)
    cell <- function() {
        n <- 20000L
        cbind(
            `FSC-A` = 10^stats::rnorm(n, 5, 0.12),
            `SSC-A` = 10^stats::rnorm(n, 4.5, 0.2)
        )
    }
    bead <- cbind(
        `FSC-A` = 10^stats::rnorm(20000, 5.2, 0.01),
        `SSC-A` = 10^stats::rnorm(20000, 4.2, 0.01)
    )
    mk <- function(x) {
        list(exprs = x, scatter_cols = c(`FSC-A` = 1L, `SSC-A` = 2L))
    }
    reads <- list(
        a = mk(cell()),
        b = mk(cell()),
        c = mk(cell()),
        beads = mk(bead)
    )
    before <- .Random.seed
    tab <- scatter_core_table(reads, controls = "beads")
    expect_identical(.Random.seed, before)
    expect_true(tab$bead_like[tab$sample_id == "beads"])
    expect_false(any(tab$bead_like[tab$sample_id != "beads"]))
    expect_lt(
        tab$log10_core_area[tab$sample_id == "beads"] + 2,
        stats::median(tab$log10_core_area[tab$sample_id != "beads"])
    )
})
