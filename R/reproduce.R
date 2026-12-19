# The reference path reads the distributed summaries. The other modes
# call the public statistical functions with the original design and seeds.
.cohorts <- c("GSE48023", "GSE48018")
.sim_targets <- c("table1", "power")
.geo_targets <- c("table2", "table3")

reproduce_simulations <- function(mode = c("reference", "quick", "full"),
                                  output_dir = NULL, workers = 1L,
                                  experiment = c("both", "size", "power")) {
    targets <- switch(match.arg(experiment), both = .sim_targets,
                      size = "table1", power = "power")
    .paper_run(match.arg(mode), output_dir, workers, targets)
}

reproduce_empirical <- function(mode = c("reference", "quick", "full"),
                                output_dir = NULL, workers = 1L,
                                cohort = c("GSE48023", "GSE48018"),
                                analysis = c("both", "full", "subsets")) {
    if (!is.character(cohort) || !length(cohort) || anyDuplicated(cohort) ||
        !all(cohort %in% .cohorts))
        stop("Select GSE48023, GSE48018 or both, without duplicates.", call. = FALSE)
    targets <- switch(match.arg(analysis), both = .geo_targets,
                      full = "table2", subsets = "table3")
    .paper_run(match.arg(mode), output_dir, workers, targets, unname(cohort))
}

reproduce_article <- function(mode = c("reference", "quick", "full"),
                              output_dir = NULL, workers = 1L) {
    .paper_run(match.arg(mode), output_dir, workers,
               c(.sim_targets, .geo_targets, "fjll"))
}

paper_report <- function(output_dir) {
    .write_report(reproduce_article("reference"), output_dir)
}

# Top-level functions keep the worker calls independent of the cluster
# connection and of the output device in the calling session.
.simulation_row <- function(i, design) {
    run_simulation(design[i, , drop = FALSE])
}

.full_cohort <- function(id, flips) {
    x <- geo_pairs(id)
    fit <- spatial_test(x, B = flips, seed = 74921538, compare = TRUE)
    data.frame(cohort = id, n = nrow(x), as.list(fit$p.value))
}

.subset_cohort <- function(i, grid, flips, reps) {
    id <- grid$cohort[i]
    rates <- subsample_test(geo_pairs(id), sizes = grid$n[i], reps = reps,
                            B = flips, seed = 98102126)
    data.frame(cohort = id, rates)
}

.simulation_tables <- function(targets, quick, work) {
    d <- simulation_design()
    d <- d[(d$s == 0 & "table1" %in% targets) |
           (d$s > 0 & "power" %in% targets), , drop = FALSE]
    if (quick) {
        d$reps <- 2L
        d$B <- 19L
    }
    sim <- do.call(rbind, work(seq_len(nrow(d)), .simulation_row, design = d))
    laws <- c(N = "Gaussian", t3 = "t3", mix = "Normal mixture")
    ans <- list()
    if ("table1" %in% targets) {
        z <- sim[sim$s == 0, , drop = FALSE]
        z$Distribution <- unname(laws[z$law])
        z[.methods] <- z[.methods] * 100
        ans$table1 <- z[order(z$n, z$p, z$rho, match(z$law, names(laws))),
                        c("n", "p", "rho", "Distribution", .methods)]
    }
    if ("power" %in% targets) {
        z <- sim[sim$s > 0, , drop = FALSE]
        ans$power <- z[order(match(z$law, names(laws)), z$s),
                       c("law", "s", .methods)]
    }
    ans
}

.empirical_tables <- function(targets, cohort, quick, work) {
    ans <- list()
    if ("table2" %in% targets) {
        ans$table2 <- do.call(rbind, work(cohort, .full_cohort,
                                         flips = if (quick) 99L else 49999L))
    }
    if ("table3" %in% targets) {
        grid <- expand.grid(n = seq(20L, 50L, by = 5L), cohort = cohort,
                            stringsAsFactors = FALSE)
        ans$table3 <- do.call(rbind, work(seq_len(nrow(grid)), .subset_cohort,
                                         grid = grid, flips = if (quick) 19L else 199L,
                                         reps = if (quick) 3L else 10000L))
    }
    ans
}

.paper_run <- function(mode, output_dir, workers, targets, cohort = .cohorts) {
    workers <- .scalar(workers, "workers", 1, .Machine$integer.max)
    if (!is.null(output_dir)) .report_dir(output_dir)
    if (mode == "reference") {
        ans <- paper_results()[setdiff(targets, "fjll")]
        for (key in intersect(targets, .geo_targets)) {
            tab <- ans[[key]]
            ans[[key]] <- tab[order(match(tab$cohort, cohort), na.last = NA),
                              , drop = FALSE]
        }
    } else {
        quick <- mode == "quick"
        work <- lapply
        if (workers > 1L) {
            cl <- parallel::makeCluster(workers)
            on.exit(parallel::stopCluster(cl), add = TRUE)
            parallel::clusterCall(cl, .libPaths, .libPaths())
            work <- function(X, fun, ...) parallel::parLapplyLB(cl, X, fun, ...)
        }
        ans <- list()
        if (any(.sim_targets %in% targets))
            ans <- .simulation_tables(targets, quick, work)
        if (any(.geo_targets %in% targets))
            ans <- c(ans, .empirical_tables(targets, cohort, quick, work))
    }
    if ("fjll" %in% targets) ans$fjll <- reproduce_fjll(mode)
    ans <- lapply(ans, function(tab) {
        rownames(tab) <- NULL
        tab
    })
    if (!is.null(output_dir)) attr(ans, "files") <- .write_report(ans, output_dir)
    ans
}

.report_dir <- function(output_dir) {
    if (!is.character(output_dir) || length(output_dir) != 1L ||
        is.na(output_dir) || !nzchar(output_dir))
        stop("Supply one nonempty output directory.", call. = FALSE)
    if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE))
        stop("Cannot create output directory ", output_dir, call. = FALSE)
    invisible(output_dir)
}

.write_report <- function(results, output_dir) {
    .report_dir(output_dir)
    filenames <- c(table1 = "Table1_Size.csv", power = "Fig1_Power.csv",
                   table2 = "Table2_Full.csv", table3 = "Table3_Rates.csv",
                   fjll = "FJLL_asymptotic_size.csv")
    paths <- stats::setNames(file.path(output_dir, filenames[names(results)]),
                             names(results))
    for (key in names(results))
        utils::write.csv(results[[key]], paths[[key]], row.names = FALSE)
    if ("power" %in% names(results)) {
        paths["figure1"] <- file.path(output_dir, "Fig1_Power.pdf")
        grDevices::pdf(paths[["figure1"]], width = 6.5, height = 4,
                       useDingbats = FALSE)
        on.exit(grDevices::dev.off(), add = TRUE)
        plot_power(results$power)
    }
    paths
}
