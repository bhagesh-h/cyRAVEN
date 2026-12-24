member <- function(n = 100L) {
    e <- seq_len(n)
    data.frame(
        event = e,
        Singlets = as.integer(e <= 80),
        `Singlets > CD3+` = as.integer(e <= 40),
        `Singlets > CD3+ > CD4+` = as.integer(e <= 20),
        `Singlets > B > CD4+` = 0L,
        check.names = FALSE
    )
}
map <- data.frame(
    manual_population = c("Singlets", "CD3+", "Singlets > CD3+ > CD4+", "CD4+"),
    cyraven_population = c("singlets", "T cells", "CD4 T cells", "T cells")
)

test_that("agreement is counted on file events and named by the first gate that differs", {
    fe <- c(1:90) # events 91-100 were removed at reading
    masks <- list(
        single_cells = fe <= 80,
        `T cells` = fe <= 40,
        `CD4 T cells` = fe <= 10
    )
    r <- manual_event_agreement(member(), masks, fe, map = map)
    # "CD4+" alone names two manual populations and is not guessed
    expect_equal(r$cyraven_population, c("singlets", "T cells", "CD4 T cells"))
    expect_equal(r$f1, c(1, 1, round(2 * 10 / 30, 4)))
    expect_equal(r$precision[3], 1)
    expect_equal(r$recall[3], 0.5)
    expect_equal(r$first_divergent_gate, c("", "", "CD4 T cells"))
    expect_equal(r$shared_parent, c("all events", "singlets", "T cells"))
    # the singlet gate differs: the T cells lose events there and not at their
    # own cut
    masks$single_cells <- fe > 20 & fe <= 80
    masks$`T cells` <- fe > 20 & fe <= 40
    r <- manual_event_agreement(member(), masks, fe, map = map)
    expect_equal(r$first_divergent_gate[1:2], c("singlets", "singlets"))
    expect_lt(r$f1[2], 0.7)
    expect_equal(r$f1_in_shared_parent[2], 1)
})

test_that("events the run did not read are left out", {
    fe <- seq(1L, 100L, 2L)
    masks <- list(`T cells` = fe <= 40)
    r <- manual_event_agreement(member(), masks, fe, read_event = fe, map = map)
    expect_equal(r$n_manual, 20)
    expect_equal(r$f1, 1)
    expect_null(manual_event_agreement(member(), masks, fe, map = map[1, ]))
})

test_that("a gate the workspace reader did not reproduce is listed and not compared", {
    d <- tempfile()
    dir.create(file.path(d, "membership"), recursive = TRUE)
    utils::write.csv(
        member(),
        file.path(d, "membership", "a.csv"),
        row.names = FALSE
    )
    utils::write.csv(
        data.frame(
            file = "a.fcs",
            path = c("Singlets", "Singlets > CD3+"),
            events = c(80, 40),
            parent_events = c(100, 80),
            flowjo_events = c(80, 45)
        ),
        file.path(d, "counts.csv"),
        row.names = FALSE
    )
    m <- read_manual_membership(d)
    expect_equal(m$refused$path, "Singlets > CD3+")
    expect_equal(m$refused$difference_pct_of_parent, 6.25)
    mp <- tempfile(fileext = ".csv")
    utils::write.csv(map, mp, row.names = FALSE)
    reads <- list(
        s1 = list(path = "/x/a.fcs", file_event = 1:100, n_events_file = 100)
    )
    gates <- list(s1 = list(masks = list(single_cells = 1:100 <= 80)))
    pops <- list(
        s1 = list(scored = list(masks = list(`T cells` = 1:100 <= 40)))
    )
    r <- manual_membership_tables(m, reads, gates, pops, mp)
    expect_match(r$events$status[2], "not compared")
    expect_true(is.na(r$events$f1[2]))
    expect_equal(r$events$f1[1], 1)
    reads$s1$n_events_file <- 90
    expect_error(
        manual_membership_tables(m, reads, gates, pops, mp),
        "not the same file"
    )
    reads$s1$path <- "/x/b.fcs"
    r <- manual_membership_tables(m, reads, gates, pops, mp)
    expect_null(r$events)
    expect_equal(r$missing, "a")
    expect_error(read_manual_membership(tempfile()), "no folder")
})
