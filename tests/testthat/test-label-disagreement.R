# A model trained on the other donors, compared with each donor's labels.

disagreement_cells <- function(n_donor = 5L, per = 2000L, seed = 5) {
    withr::local_seed(seed)
    do.call(
        rbind,
        lapply(seq_len(n_donor), function(d) {
            cd4 <- stats::rbinom(per, 1, 0.4) == 1
            nk <- !cd4 & stats::rbinom(per, 1, 0.1) == 1
            data.frame(
                sample_id = sprintf("D%d", d),
                CD4 = stats::rnorm(per, ifelse(cd4, 4, 0), 0.4),
                CD56 = stats::rnorm(per, ifelse(nk, 4, 0), 0.4),
                external_label = ifelse(
                    cd4,
                    "CD4 T",
                    ifelse(nk, "NK", "other")
                ),
                stringsAsFactors = FALSE
            )
        })
    )
}

test_that("labels that agree across donors give no disagreement", {
    d <- disagreement_cells()
    r <- suppressMessages(label_disagreement(d, c("CD4", "CD56"), d$sample_id))
    expect_setequal(r$summary$label, c("CD4 T", "NK", "other"))
    expect_true(all(r$summary$share_disagree < 0.005))
    expect_true(all(r$summary$sensitivity > 0.99 & r$summary$ppv > 0.99))
    expect_true(all(
        is.na(r$summary$worst_donor) | r$summary$share_disagree_worst > 0
    ))
})

test_that("the donor whose labels were cut in the wrong place is named", {
    d <- disagreement_cells()
    # In D3 a third of the CD4 T cells are labelled "other", as a cut set too
    # high does.
    i <- which(d$sample_id == "D3" & d$external_label == "CD4 T")
    hit <- i[d$CD4[i] > stats::quantile(d$CD4[i], 2 / 3)]
    d$external_label[hit] <- "other"
    r <- suppressMessages(label_disagreement(d, c("CD4", "CD56"), d$sample_id))
    o <- r$summary[r$summary$label == "other", ]
    expect_identical(o$worst_donor, "D3")
    expect_identical(o$other_label, "CD4 T")
    p <- r$per_donor[r$per_donor$label == "other", ]
    n3 <- sum(d$sample_id == "D3" & d$external_label == "other")
    expect_equal(
        p$share_disagree[p$donor == "D3"],
        length(hit) / n3,
        tolerance = 0.02
    )
    expect_true(all(p$share_disagree[p$donor != "D3"] < 0.01))
    # The positive predictive value shows it from the other side.
    q <- r$per_donor[r$per_donor$label == "CD4 T", ]
    expect_lt(q$ppv[q$donor == "D3"], 0.72)
    expect_gt(min(q$ppv[q$donor != "D3"]), 0.99)
})

test_that("a rare label is represented in training and keeps its true share of votes", {
    d <- disagreement_cells(per = 8000L)
    # About 0.3% of the cells, clearly apart from the rest.
    withr::local_seed(2)
    i <- which(d$external_label == "other")
    i <- i[sample.int(length(i), 120L)]
    d$CD4[i] <- d$CD4[i] + 8
    d$external_label[i] <- "rare"
    r <- suppressMessages(label_disagreement(
        d,
        c("CD4", "CD56"),
        d$sample_id,
        max_cells = 2000L,
        min_train = 50L,
        min_cells = 3L
    ))
    s <- r$summary[r$summary$label == "rare", ]
    expect_identical(s$note, "")
    expect_gt(s$sensitivity, 0.95)
    expect_gt(s$ppv, 0.95)

    # The same cells placed inside the "other" cells: the label has no marker
    # behind it, and cells of "other" must not be called rare because training
    # held more of them than the data does.
    d$CD4[i] <- d$CD4[i] - 8
    r <- suppressMessages(label_disagreement(
        d,
        c("CD4", "CD56"),
        d$sample_id,
        max_cells = 2000L,
        min_train = 50L,
        min_cells = 3L
    ))
    expect_lt(r$summary$sensitivity[r$summary$label == "rare"], 0.2)
    expect_gt(r$summary$sensitivity[r$summary$label == "other"], 0.95)
})

test_that("a label with too few training cells is not given a score", {
    d <- disagreement_cells()
    d$external_label[which(d$external_label == "other")[1:12]] <- "seen once"
    r <- suppressMessages(label_disagreement(d, c("CD4", "CD56"), d$sample_id))
    s <- r$summary[r$summary$label == "seen once", ]
    expect_true(is.na(s$sensitivity) && is.na(s$share_disagree))
    expect_match(s$note, "not assessed")
})

test_that("samples of one person are left out together, and too few donors skip", {
    d <- disagreement_cells(4L)
    who <- c(D1 = "P1", D2 = "P1", D3 = "P2", D4 = "P2")[d$sample_id]
    expect_null(suppressMessages(label_disagreement(d, c("CD4", "CD56"), who)))
    who <- c(D1 = "P1", D2 = "P1", D3 = "P2", D4 = "P3")[d$sample_id]
    r <- suppressMessages(label_disagreement(d, c("CD4", "CD56"), who))
    expect_setequal(r$per_donor$donor, c("P1", "P2", "P3"))
    expect_equal(sum(r$per_donor$n_cells), nrow(d))
})

test_that("a marker missing in one sample is left out, not the sample", {
    d <- disagreement_cells()
    d$CD8 <- stats::rnorm(nrow(d))
    d$CD8[d$sample_id == "D2"] <- NA
    expect_message(
        r <- label_disagreement(d, c("CD4", "CD56", "CD8"), d$sample_id),
        "CD8"
    )
    expect_equal(sum(r$per_donor$n_cells), nrow(d))
})

test_that("the result does not depend on the number of cores or touch the seed", {
    skip_on_os("windows")
    d <- disagreement_cells(per = 1000L)
    set.seed(1)
    a <- get(".Random.seed", .GlobalEnv)
    r1 <- suppressMessages(label_disagreement(
        d,
        c("CD4", "CD56"),
        d$sample_id,
        max_cells = 500L
    ))
    expect_identical(get(".Random.seed", .GlobalEnv), a)
    r2 <- suppressMessages(label_disagreement(
        d,
        c("CD4", "CD56"),
        d$sample_id,
        max_cells = 500L,
        cores = 2L
    ))
    expect_identical(r1, r2)
})

test_that("the labels cyRAVEN writes can be read back", {
    f <- withr::local_tempfile(fileext = ".csv.gz")
    con <- gzfile(f, "w")
    utils::write.csv(
        data.frame(
            sample_id = "S1",
            file_event = c(4, 9),
            label = c("A", "B"),
            A = 1:0,
            B = 0:1
        ),
        con,
        row.names = FALSE
    )
    close(con)
    l <- suppressMessages(read_external_labels(f))
    expect_identical(l$event_index, c(4L, 9L))
    expect_identical(l$label, c("A", "B"))
})
