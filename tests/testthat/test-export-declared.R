# The declared populations of a sample, written as Gating-ML 2.0, must select
# the cells the sample's populations were counted from. Checked by evaluating
# the document with flowCore's own Gating-ML transforms and gates.

# A minimal Gating-ML evaluator: fasinh transforms, RectangleGate, PolygonGate,
# EllipsoidGate, BooleanGate `or`, parent_id. `raw` holds the values the file
# stores.
gml_membership <- function(path, raw) {
    doc <- XML::xmlParse(path)
    ns <- c(
        g = "http://www.isac-net.org/std/Gating-ML/v2.0/gating",
        d = "http://www.isac-net.org/std/Gating-ML/v2.0/datatypes",
        t = "http://www.isac-net.org/std/Gating-ML/v2.0/transformations"
    )
    at <- function(n, k) unname(XML::xmlAttrs(n)[k])
    tr <- list()
    for (n in XML::getNodeSet(doc, "//t:transformation", ns)) {
        f <- XML::xmlChildren(n)[[1]]
        p <- as.numeric(XML::xmlAttrs(f)[c("T", "M", "A")])
        tr[[at(n, "id")]] <- local({
            p <- p
            function(v) {
                as.numeric(flowCore::eval(flowCore::asinhtGml2(
                    parameters = "v",
                    T = p[1],
                    M = p[2],
                    A = p[3]
                ))(cbind(v = v)))
            }
        })
    }
    dimval <- function(d) {
        v <- raw[, at(XML::getNodeSet(d, "d:fcs-dimension", ns)[[1]], "name")]
        t <- at(d, "transformation-ref")
        if (is.na(t)) v else tr[[t]](v)
    }
    mem <- list()
    for (g in XML::getNodeSet(
        doc,
        paste(
            "/g:Gating-ML/g:RectangleGate | /g:Gating-ML/g:PolygonGate |",
            "/g:Gating-ML/g:EllipsoidGate | /g:Gating-ML/g:BooleanGate"
        ),
        ns
    )) {
        type <- XML::xmlName(g)
        m <- if (type == "BooleanGate") {
            Reduce(
                `|`,
                mem[vapply(
                    XML::getNodeSet(g, ".//g:gateReference", ns),
                    at,
                    "",
                    "ref"
                )]
            )
        } else {
            dims <- XML::getNodeSet(g, "g:dimension", ns)
            V <- vapply(dims, dimval, numeric(nrow(raw)))
            colnames(V) <- paste0("d", seq_along(dims))
            ff <- flowCore::flowFrame(V)
            gt <- if (type == "RectangleGate") {
                lo <- as.numeric(vapply(dims, at, "", "min"))
                hi <- as.numeric(vapply(dims, at, "", "max"))
                lo[is.na(lo)] <- -Inf
                hi[is.na(hi)] <- Inf
                flowCore::rectangleGate(
                    filterId = "g",
                    .gate = stats::setNames(
                        lapply(seq_along(lo), function(i) c(lo[i], hi[i])),
                        colnames(V)
                    )
                )
            } else if (type == "EllipsoidGate") {
                mu <- as.numeric(vapply(
                    XML::getNodeSet(g, "g:mean/g:coordinate", ns),
                    at,
                    "",
                    "value"
                ))
                cv <- matrix(
                    as.numeric(vapply(
                        XML::getNodeSet(
                            g,
                            "g:covarianceMatrix/g:row/g:entry",
                            ns
                        ),
                        at,
                        "",
                        "value"
                    )),
                    2,
                    byrow = TRUE,
                    dimnames = list(colnames(V), colnames(V))
                )
                d2 <- as.numeric(at(
                    XML::getNodeSet(g, "g:distanceSquare", ns)[[1]],
                    "value"
                ))
                flowCore::ellipsoidGate(
                    filterId = "g",
                    .gate = cv,
                    mean = stats::setNames(mu, colnames(V)),
                    distance = sqrt(d2)
                )
            } else {
                co <- as.numeric(vapply(
                    XML::getNodeSet(g, ".//g:coordinate", ns),
                    at,
                    "",
                    "value"
                ))
                flowCore::polygonGate(
                    filterId = "g",
                    .gate = matrix(
                        co,
                        ncol = 2,
                        byrow = TRUE,
                        dimnames = list(NULL, colnames(V))
                    )
                )
            }
            as.logical(flowCore::`%in%`(ff, gt))
        }
        par <- at(g, "parent_id")
        if (!is.na(par)) {
            m <- m & mem[[par]]
        }
        mem[[at(g, "id")]] <- m
    }
    mem
}

test_that("the declared gates select the cells each population was counted from", {
    skip_if_not_installed("flowCore")
    skip_if_not_installed("XML")
    withr::local_seed(5)
    n <- 2500
    t <- c(stats::rnorm(n, -1.2, 0.3), stats::rnorm(n, 1.2, 0.3))
    u <- stats::rnorm(2 * n, 0, 1.5)
    mono <- cbind(
        CD45 = 3,
        CD3 = 0,
        CD14 = 4 + (t + u) / sqrt(2) * 0.4,
        CD16 = 2 + (u - t) / sqrt(2) * 0.4,
        CD56 = stats::rnorm(2 * n, 0, 0.4)
    )
    lym <- cbind(
        CD45 = 3.5,
        CD3 = stats::rnorm(3000, c(0, 3), 0.3),
        CD14 = stats::rnorm(3000, 0, 0.3),
        CD16 = stats::rnorm(3000, c(0, 0, 2), 0.3),
        CD56 = stats::rnorm(3000, c(2, 0, 0), 0.4)
    )
    debris <- cbind(CD45 = 0.2, CD3 = 0, CD14 = 0, CD16 = 0, CD56 = 0)[
        rep(1, 400),
    ]
    tm <- rbind(mono, lym, debris)
    tm <- tm + stats::rnorm(length(tm), 0, 0.05)
    spec <- resolve_population_parents(list(
        `T cells` = list(CD3 = "above"),
        Monocytes = list(CD3 = "below", CD14 = "above"),
        `NK-like` = list(
            CD3 = "below",
            CD14 = "below",
            any_of = list(CD56 = "above", CD16 = "above")
        ),
        `Classical monocytes` = list(
            parent = "Monocytes",
            pair = list(markers = c("CD14", "CD16"), toward = c("high", "low"))
        ),
        `CD16-low monocytes` = list(parent = "Monocytes", CD16 = "below")
    ))
    k <- "pair(CD14,-CD16) in Monocytes"
    tm <- cbind(tm, NA_real_)
    colnames(tm)[ncol(tm)] <- k
    cd45 <- tm[, "CD45"] > 1.5
    thr <- c(CD45 = 1.5, CD3 = 1.5, CD14 = 2, CD16 = 1, CD56 = 1)
    sc <- derive_scoped_cuts(tm, thr, cd45, spec)
    pp <- attr(sc, "pair_columns")[[k]]
    tm[, k] <- pp$values
    s <- score_populations(tm, thr, cd45, spec, scoped = sc, quiet = TRUE)
    pp$values <- NULL
    tr <- make_transform("arcsinh", cofactor = 150)
    mk <- c("CD45", "CD3", "CD14", "CD16", "CD56")
    raw <- vapply(mk, function(m) tr$inv(tm[, m], m), numeric(nrow(tm)))
    colnames(raw) <- paste0(mk, "-A")
    path <- withr::local_tempfile(fileext = ".xml")
    write_declared_gating_ml(
        "s1",
        list(cd45_threshold = thr[["CD45"]], viability_marker = NA),
        list(
            thresholds = thr,
            hi_thresholds = NULL,
            scoped = sc,
            pairs = stats::setNames(list(pp), k),
            scored = s,
            tmat = tm
        ),
        spec,
        path,
        transform = tr,
        channel_map = stats::setNames(colnames(raw), mk)
    )
    mem <- gml_membership(path, raw)
    expect_identical(mem[["cd45_pos"]], cd45)
    ids <- names(mem)[grepl("^pop[0-9]+_", names(mem))]
    for (p in names(s$masks)) {
        id <- ids[
            sub("^pop[0-9]+_", "", ids) == gsub("[^A-Za-z0-9_.-]", "_", p)
        ]
        expect_length(id, 1L)
        expect_identical(mem[[id]], s$masks[[p]], label = p)
    }
    # the populations are not empty, so the comparison means something
    expect_true(all(vapply(s$masks, sum, 0) > 0))
    expect_gt(sum(s$masks[["Classical monocytes"]]), 1000)
    expect_gt(sum(s$masks[["NK-like"]]), 500)
    x <- paste(readLines(path), collapse = "\n")
    expect_match(x, "<gating:BooleanGate")
    expect_match(x, "<gating:PolygonGate")
})

test_that("a contour is written as the ellipse it gated with", {
    skip_if_not_installed("flowCore")
    skip_if_not_installed("XML")
    skip_if_not_installed("flowClust")
    withr::local_seed(8)
    n <- 3000
    mono <- rbind(
        cbind(
            CD14 = stats::rnorm(n, 4, 0.35),
            CD16 = stats::rnorm(n, 0.8, 0.35)
        ),
        cbind(
            CD14 = stats::rnorm(n / 3, 3.3, 0.35),
            CD16 = stats::rnorm(n / 3, 2, 0.35)
        )
    )
    tm <- cbind(CD45 = 3, CD3 = stats::rnorm(nrow(mono), 0, 0.2), mono)
    tm <- rbind(
        tm,
        cbind(
            CD45 = 3,
            CD3 = stats::rnorm(1500, 3, 0.3),
            CD14 = stats::rnorm(1500, 0, 0.3),
            CD16 = stats::rnorm(1500, 0, 0.3)
        )
    )
    spec <- resolve_population_parents(list(
        Monocytes = list(CD3 = "below", CD14 = "above"),
        `Classical monocytes` = list(
            parent = "Monocytes",
            contour = list(
                markers = c("CD14", "CD16"),
                toward = c("high", "low")
            )
        )
    ))
    k <- "contour(CD14 high, CD16 low) in Monocytes"
    tm <- cbind(tm, NA_real_)
    colnames(tm)[ncol(tm)] <- k
    cd45 <- rep(TRUE, nrow(tm))
    thr <- c(CD45 = 1.5, CD3 = 1.5, CD14 = 2)
    sc <- derive_scoped_cuts(tm, thr, cd45, spec)
    cf <- attr(sc, "contour_columns")[[k]]
    tm[, k] <- cf$values
    cf$values <- NULL
    s <- score_populations(tm, thr, cd45, spec, scoped = sc, quiet = TRUE)
    tr <- make_transform("arcsinh", cofactor = 150)
    mk <- c("CD45", "CD3", "CD14", "CD16")
    raw <- vapply(mk, function(m) tr$inv(tm[, m], m), numeric(nrow(tm)))
    colnames(raw) <- paste0(mk, "-A")
    path <- withr::local_tempfile(fileext = ".xml")
    write_declared_gating_ml(
        "s1",
        list(cd45_threshold = thr[["CD45"]], viability_marker = NA),
        list(
            thresholds = thr,
            hi_thresholds = NULL,
            scoped = sc,
            contours = stats::setNames(list(cf), k),
            scored = s,
            tmat = tm
        ),
        spec,
        path,
        transform = tr,
        channel_map = stats::setNames(colnames(raw), mk)
    )
    expect_match(
        paste(readLines(path), collapse = "\n"),
        "<gating:EllipsoidGate"
    )
    mem <- gml_membership(path, raw)
    id <- grep("Classical_monocytes$", names(mem), value = TRUE)
    expect_length(id, 1L)
    expect_gt(sum(s$masks[["Classical monocytes"]]), 1500)
    # no event is expected to lie on the contour itself
    expect_identical(mem[[id]], s$masks[["Classical monocytes"]])
})

test_that("the side of a pair line is a polygon on that side", {
    ln <- c(a = 0.8, b = -0.5, c = 0.3)
    for (dir in c("above", "below")) {
        poly <- pair_half_plane(ln, dir, ux = 2, uy = 3, big = 10)
        s <- if (dir == "above") 1 else -1
        # every vertex is on the kept side or on the line
        expect_true(all(
            s *
                (ln[["a"]] *
                    2 *
                    poly[, 1] +
                    ln[["b"]] * 3 * poly[, 2] -
                    ln[["c"]]) >=
                -1e-9
        ))
        # area of the kept part of the square, against the polygon's (shoelace)
        g <- as.matrix(expand.grid(
            x = seq(-10, 10, length.out = 401),
            y = seq(-10, 10, length.out = 401)
        ))
        kept <- mean(
            s * (ln[["a"]] * 2 * g[, 1] + ln[["b"]] * 3 * g[, 2] - ln[["c"]]) >
                0
        )
        area <- abs(sum(
            poly[, 1] *
                c(poly[-1, 2], poly[1, 2]) -
                c(poly[-1, 1], poly[1, 1]) * poly[, 2]
        )) /
            2
        expect_equal(area / 400, kept, tolerance = 0.01)
    }
})

test_that("a comment cannot be closed early by a population name", {
    expect_false(grepl("--", xml_comment_text("A--B---C")))
})

test_that("a CD45+ parent that keeps CD66b+ granulocytes is written as CD45 or CD66b", {
    skip_if_not_installed("flowCore")
    skip_if_not_installed("XML")
    withr::local_seed(7)
    n <- 3000
    gran <- seq_len(n) %% 2 == 1
    tm <- cbind(
        CD45 = ifelse(
            gran,
            stats::rnorm(n, 0.8, 0.4),
            stats::rnorm(n, 3.5, 0.4)
        ),
        CD66b = ifelse(
            gran,
            stats::rnorm(n, 3, 0.4),
            stats::rnorm(n, 0.3, 0.3)
        ),
        CD3 = ifelse(
            !gran & seq_len(n) %% 4 == 0,
            stats::rnorm(n, 3, 0.3),
            stats::rnorm(n, 0, 0.3)
        )
    )
    tr <- make_transform("arcsinh", cofactor = 5)
    mk <- colnames(tm)
    raw <- vapply(mk, function(m) tr$inv(tm[, m], m), numeric(n))
    colnames(raw) <- paste0(mk, "Di")
    or <- list(
        marker = "CD66b",
        threshold = asinh(10 / 5),
        mask = raw[, "CD66bDi"] > 10
    )
    cd45 <- cd45_parent_pass(tm[, "CD45"], asinh(10 / 5), or)
    # the condition matters
    expect_gt(sum(cd45 & tm[, "CD45"] <= asinh(10 / 5)), 1000)
    spec <- resolve_population_parents(list(`T cells` = list(CD3 = "above")))
    thr <- c(CD45 = asinh(10 / 5), CD66b = asinh(10 / 5), CD3 = 1.5)
    s <- score_populations(tm, thr, cd45, spec, quiet = TRUE)
    path <- withr::local_tempfile(fileext = ".xml")
    write_declared_gating_ml(
        "s1",
        list(
            cd45_threshold = thr[["CD45"]],
            viability_marker = NA,
            cd45_or = or
        ),
        list(thresholds = thr, hi_thresholds = NULL, scored = s, tmat = tm),
        spec,
        path,
        transform = tr,
        channel_map = stats::setNames(colnames(raw), mk)
    )
    mem <- gml_membership(path, raw)
    expect_identical(mem[["cd45_pos"]], cd45)
    id <- names(mem)[grepl("^pop[0-9]+_T_cells$", names(mem))]
    expect_identical(mem[[id]], s$masks[["T cells"]])
})
