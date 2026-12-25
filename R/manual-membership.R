# Agreement with manual gating, cell by cell
#
# Two gatings can give the same percentage from different cells. With the manual
# membership of each event the differences can be located, at the gate of the
# population or at an earlier one.
#
# A FlowJo workspace stores gates and counts and no lists of events. GateLab
# (MIT, github.com/david-priest/GateLab) evaluates a workspace and writes one
# 0/1 column per population. inst/scripts/manual_from_flowjo.sh runs a fixed
# version of it in a container. Any table of the same form can be used.
#
# GateLab writes FlowJo's own count beside its own. Where the two differ by more
# than half a percent of the parent, the gate was not reproduced, and the
# population is listed and not compared.

# Names a map may give to the gates before the populations, and the mask each
# is.
MANUAL_PREGATES <- c(
    leukocytes = "leukocytes",
    scatter = "leukocytes",
    cells = "leukocytes",
    singlets = "single_cells",
    single_cells = "single_cells",
    live = "live_cells",
    live_cells = "live_cells",
    "cd45+" = "cd45_pos",
    cd45_pos = "cd45_pos"
)

#' Read per-event manual gates
#'
#' @param dir folder with one CSV per FCS file, or the folder holding it as
#'   `membership/` beside `counts.csv`, as GateLab writes them. Each CSV has a
#'   column `event`, the event's number in the file from 1, and one 0/1 column
#'   per population, named by its path: `Singlets > Live > CD3+`.
#' @param tolerance largest difference between the two counts of a population,
#'   as a share of its parent.
#' @return list(files = named paths, refused = data.frame `file`, `path`,
#'   `events`, `flowjo_events`, `difference_pct_of_parent`). File names carry no
#'   extension.
#' @keywords internal
read_manual_membership <- function(dir, tolerance = 0.005) {
    if (!dir.exists(dir)) {
        stop("--manual-membership: no folder ", dir, call. = FALSE)
    }
    sub <- file.path(dir, "membership")
    f <- list.files(
        if (dir.exists(sub)) sub else dir,
        "[.]csv(\\.gz)?$",
        full.names = TRUE,
        ignore.case = TRUE
    )
    f <- f[!tolower(basename(f)) %in% "counts.csv"]
    if (!length(f)) {
        stop("--manual-membership: no CSV file in ", dir, call. = FALSE)
    }
    stem <- function(x) {
        sub(
            "[.](fcs|csv)$",
            "",
            sub("[.]gz$", "", basename(x)),
            ignore.case = TRUE
        )
    }
    refused <- data.frame(
        file = character(0),
        path = character(0),
        events = integer(0),
        flowjo_events = integer(0),
        difference_pct_of_parent = numeric(0)
    )
    cf <- file.path(c(dir, dirname(dir)), "counts.csv")
    cf <- cf[file.exists(cf)]
    if (length(cf)) {
        k <- utils::read.csv(
            cf[1],
            check.names = FALSE,
            stringsAsFactors = FALSE
        )
        if (
            all(
                c(
                    "file",
                    "path",
                    "events",
                    "parent_events",
                    "flowjo_events"
                ) %in%
                    names(k)
            )
        ) {
            d <- abs(k$events - k$flowjo_events) / pmax(1, k$parent_events)
            w <- which(d > tolerance)
            refused <- data.frame(
                file = stem(k$file[w]),
                path = k$path[w],
                events = k$events[w],
                flowjo_events = k$flowjo_events[w],
                difference_pct_of_parent = round(100 * d[w], 3),
                stringsAsFactors = FALSE
            )
        }
    }
    list(files = stats::setNames(f, stem(f)), refused = refused)
}

#' Agreement of two gates on the same events
#' @param a,b logical, manual and cyRAVEN membership.
#' @return c(n_manual, n_cyraven, n_both, precision, recall, f1). Precision and
#'   recall take the manual gate as the reference.
#' @keywords internal
event_agreement <- function(a, b) {
    na <- sum(a)
    nb <- sum(b)
    ab <- sum(a & b)
    c(
        n_manual = na,
        n_cyraven = nb,
        n_both = ab,
        precision = if (nb) ab / nb else NA_real_,
        recall = if (na) ab / na else NA_real_,
        f1 = if (na + nb) 2 * ab / (na + nb) else NA_real_
    )
}

#' Compare one sample's gates with the manual ones, event by event
#'
#' @param member data.frame of one membership file: `event` and a 0/1 column per
#'   manual population, named by path.
#' @param masks named list of cyRAVEN's masks: the gates before the populations
#'   ([apply_gate_hierarchy()]) and the populations.
#' @param file_event the event number of each row of the masks.
#' @param read_event the event numbers the run read, NULL for the whole file.
#'   Others are left out of the comparison.
#' @param map data.frame `manual_population`, `cyraven_population`, or NULL to
#'   use only equal names. A manual population is named by its path or, where
#'   only one has it, by its last part. cyRAVEN's gates before the populations
#'   are `leukocytes`, `singlets`, `live` and `CD45+`.
#' @param refused paths not to compare.
#' @param good F1 from which two gates count as the same.
#' @return data.frame: `manual_population`, `cyraven_population`, the columns of
#'   [event_agreement()], `shared_parent` and `f1_in_shared_parent` (the same
#'   F1 among the events that both gatings put into the nearest manual ancestor
#'   with a counterpart), `first_divergent_gate` and `status`.
#' @keywords internal
manual_event_agreement <- function(
    member,
    masks,
    file_event,
    read_event = NULL,
    map = NULL,
    refused = character(0),
    good = 0.95
) {
    paths <- setdiff(names(member), "event")
    parts <- strsplit(paths, "\\s*>\\s*")
    leaf <- vapply(parts, function(p) p[length(p)], "")
    if (is.null(map)) {
        map <- data.frame(
            manual_population = leaf,
            cyraven_population = leaf,
            stringsAsFactors = FALSE
        )
    }
    find <- function(m) {
        i <- which(paths == m)
        if (!length(i)) {
            i <- which(leaf == m)
        }
        if (length(i) == 1L) i else NA_integer_
    }
    at <- vapply(map$manual_population, find, integer(1), USE.NAMES = FALSE)
    pre <- MANUAL_PREGATES[tolower(trimws(map$cyraven_population))]
    mask <- ifelse(
        map$cyraven_population %in% names(masks),
        map$cyraven_population,
        pre
    )
    ok <- !is.na(at) & !is.na(mask) & mask %in% names(masks) & !duplicated(at)
    if (!any(ok)) {
        return(NULL)
    }
    at <- at[ok]
    mask <- unname(mask[ok])
    nm <- map$cyraven_population[ok]
    ev <- member$event
    use <- if (is.null(read_event)) {
        rep(TRUE, length(ev))
    } else {
        ev %in% read_event
    }
    man <- lapply(at, function(i) member[[paths[i]]][use] %in% 1)
    pos <- match(ev[use], file_event)
    cy <- lapply(mask, function(m) {
        v <- masks[[m]][pos]
        v[is.na(v)] <- FALSE
        v
    })
    f1 <- vapply(
        seq_along(at),
        function(k) event_agreement(man[[k]], cy[[k]])[["f1"]],
        numeric(1)
    )
    out <- lapply(seq_along(at), function(k) {
        p <- parts[[at[k]]]
        # mapped ancestors, from the top, then the population itself
        anc <- which(vapply(
            at,
            function(j) {
                length(parts[[j]]) < length(p) &&
                    identical(parts[[j]], p[seq_along(parts[[j]])])
            },
            logical(1)
        ))
        anc <- anc[order(lengths(parts[at[anc]]))]
        chain <- c(anc, k)
        off <- chain[!is.na(f1[chain]) & f1[chain] < good]
        up <- if (length(anc)) anc[length(anc)] else NA_integer_
        both <- if (is.na(up)) rep(TRUE, sum(use)) else man[[up]] & cy[[up]]
        r <- data.frame(
            manual_population = paths[at[k]],
            cyraven_population = nm[k],
            t(event_agreement(man[[k]], cy[[k]])),
            shared_parent = if (is.na(up)) "all events" else nm[up],
            f1_in_shared_parent = event_agreement(
                man[[k]][both],
                cy[[k]][both]
            )[["f1"]],
            first_divergent_gate = if (length(off)) nm[off[1]] else "",
            status = "compared",
            stringsAsFactors = FALSE
        )
        if (paths[at[k]] %in% refused) {
            r[c("precision", "recall", "f1", "f1_in_shared_parent")] <- NA_real_
            r$first_divergent_gate <- NA_character_
            r$status <- "not compared: the workspace's own count was not reproduced"
        }
        r
    })
    out <- do.call(rbind, out)
    for (c in c("precision", "recall", "f1", "f1_in_shared_parent")) {
        out[[c]] <- round(out[[c]], 4)
    }
    out
}

#' Compare every sample with its manual gates
#'
#' @param manual result of [read_manual_membership()].
#' @param reads,gates,pops the run's reads, gate results and scored populations.
#' @param map_path the `--manual-map` CSV, or NULL.
#' @return list(events, missing): the comparison with `sample_id`, or NULL, and
#'   the membership files that matched no sample.
#' @keywords internal
manual_membership_tables <- function(
    manual,
    reads,
    gates,
    pops,
    map_path = NULL
) {
    map <- if (!is.null(map_path) && nzchar(map_path)) {
        utils::read.csv(map_path, check.names = FALSE, stringsAsFactors = FALSE)
    }
    if (
        !is.null(map) &&
            !all(c("manual_population", "cyraven_population") %in% names(map))
    ) {
        stop(
            "--manual-map: ",
            map_path,
            " needs columns manual_population, cyraven_population",
            call. = FALSE
        )
    }
    ids <- intersect(names(pops), intersect(names(reads), names(gates)))
    file_of <- sub(
        "[.]fcs$",
        "",
        basename(vapply(ids, function(s) reads[[s]]$path %||% "", "")),
        ignore.case = TRUE
    )
    ev <- lapply(seq_along(ids), function(i) {
        f <- manual$files[match(file_of[i], names(manual$files))]
        if (is.na(f)) {
            return(NULL)
        }
        m <- utils::read.csv(f, check.names = FALSE)
        if (!"event" %in% names(m)) {
            stop(
                "--manual-membership: ",
                f,
                " has no column 'event'",
                call. = FALSE
            )
        }
        rd <- reads[[ids[i]]]
        n <- rd$n_events_file
        if (!is.null(n) && !is.na(n) && max(m$event) > n) {
            stop(
                "--manual-membership: ",
                basename(f),
                " numbers ",
                max(m$event),
                " events, the FCS file holds ",
                n,
                ". They are not the same file",
                call. = FALSE
            )
        }
        r <- manual_event_agreement(
            m,
            c(gates[[ids[i]]]$masks, pops[[ids[i]]]$scored$masks),
            rd$file_event,
            rd$file_event_read,
            map,
            manual$refused$path[manual$refused$file == file_of[i]]
        )
        if (!is.null(r)) cbind(sample_id = ids[i], r, stringsAsFactors = FALSE)
    })
    list(
        events = do.call(rbind, ev),
        missing = setdiff(names(manual$files), file_of)
    )
}
