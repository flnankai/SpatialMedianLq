# Usage: Rscript reproduce.R [archive|quick|full|cohorts] [new-output-directory] [workers]
# The default is an offline audit of stored ranks and tables.
library(SpatialMedianLq)
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "archive"
out <- if (length(args) >= 2) args[2] else paste0("SpatialMedianLq-", mode)
workers <- if (length(args) >= 3) as.integer(args[3]) else 1L
stopifnot(mode %in% c("archive", "quick", "full", "cohorts"),
          is.finite(workers), workers >= 1L)
if (!dir.exists(out)) dir.create(out, recursive = TRUE)
ref <- paper_results()
methods <- names(ref$table3)[-(1:2)]
cohorts <- ref$table2$cohort
sizes <- seq(20L, 50L, by = 5L)
put <- function(tab, name) {
    utils::write.csv(tab, file.path(out, paste0(name, ".csv")), row.names = FALSE)
}
draw <- function(power) {
    grDevices::pdf(file.path(out, "Fig1_Power.pdf"), width = 6.5, height = 4,
                   useDingbats = FALSE)
    on.exit(grDevices::dev.off(), add = TRUE)
    plot_power(power)
}
# Decode the stored integer ranks for all 14 sets of 10,000 subsets.
archive <- function() {
    z <- readRDS(system.file("extdata", "subset_ranks.rds", package = "SpatialMedianLq",
                             mustWork = TRUE))
    r <- do.call(rbind, lapply(cohorts, function(id) {
        do.call(rbind, lapply(sizes, function(n) {
            raw <- z[[id]][[as.character(n)]]
            stopifnot(identical(dim(raw), c(10000L, 9L)),
                      identical(colnames(raw), methods))
            ranks <- matrix(as.integer(raw), nrow = 10000L, dimnames = dimnames(raw))
            stopifnot(min(ranks) >= 1, max(ranks) <= 200)
            data.frame(cohort = id, n = n, as.list(colSums(ranks <= 10L) / 100))
        }))
    }))
    stopifnot(isTRUE(all.equal(r, ref$table3, check.attributes = FALSE)))
    put(ref$table1, "Table1_Size")
    put(ref$table2, "Table2_Full")
    put(r, "Table3_Rates")
    put(ref$power, "Fig1_Power")
    draw(ref$power)
    message("Reference outputs written. Verified all 126 rates against 140,000 stored draws.")
}

replay <- function(mode, workers) {
    quick <- mode == "quick"
    design <- simulation_design()
    if (quick) {
        design$reps <- 2L
        design$B <- 19L
    }
    reps <- if (quick) 3L else 10000L
    B <- if (quick) 19L else 199L
    full_B <- if (quick) 99L else 49999L
    if (workers > 1L) {
        cl <- parallel::makeCluster(workers)
        on.exit(parallel::stopCluster(cl), add = TRUE)
        parallel::clusterCall(cl, function(paths) {
            .libPaths(paths)
            library(SpatialMedianLq)
            NULL
        }, .libPaths())
        work <- function(X, f, ...) parallel::parLapplyLB(cl, X, f, ...)
    } else work <- lapply
    if (mode != "cohorts") {
        message("Recomputing the simulation designs.")
        sim <- do.call(rbind, work(seq_len(nrow(design)), function(i, d) {
            SpatialMedianLq::run_simulation(d[i, , drop = FALSE])
        }, d = design))
        size <- sim[sim$s == 0, ]
        dist <- c(N = "Gaussian", t3 = "t3", mix = "Normal mixture")
        size$Distribution <- unname(dist[size$law])
        size <- size[order(size$n, size$p, size$rho, match(size$law, names(dist))),
                     names(ref$table1)]
        size[methods] <- size[methods] * 100
        power <- sim[sim$s > 0, names(ref$power)]
        power <- power[order(match(power$law, names(dist)), power$s), ]
        put(size, "Table1_Size")
        put(power, "Fig1_Power")
        draw(power)
    }
    message("Recomputing full-cohort tests.")
    full <- do.call(rbind, work(cohorts, function(id, flips) {
        x <- SpatialMedianLq::geo_pairs(id)
        p <- SpatialMedianLq::spatial_test(x, B = flips, seed = 74921538, compare = TRUE)$p.value
        data.frame(cohort = id, n = nrow(x), as.list(p))
    }, flips = full_B))
    put(full, "Table2_Full")
    message("Recomputing nested subsets.")
    grid <- expand.grid(n = sizes, cohort = cohorts, stringsAsFactors = FALSE)
    rates <- do.call(rbind, work(seq_len(nrow(grid)), function(i, grid, flips, R) {
        id <- grid$cohort[i]
        x <- SpatialMedianLq::geo_pairs(id)
        z <- SpatialMedianLq::subsample_test(x, sizes = grid$n[i], reps = R,
                                         B = flips, seed = 98102126)
        data.frame(cohort = id, z)
    }, grid = grid, flips = B, R = reps))
    put(rates, "Table3_Rates")
    if (quick) {
        message("Short run complete. These are test settings, not manuscript estimates.")
    } else {
        results <- list(table2 = full, table3 = rates)
        if (mode == "full") results <- c(results, list(table1 = size, power = power))
        for (nm in names(results)) {
            v <- results[[nm]]
            r <- ref[[nm]]
            fields <- setdiff(names(r), methods)
            stopifnot(isTRUE(all.equal(v[fields], r[fields], check.attributes = FALSE)))
            message(nm, " maximum absolute deviation from reference = ",
                    max(abs(as.matrix(v[methods]) - as.matrix(r[methods]))))
        }
    }
}
if (mode == "archive") archive() else replay(mode, workers)
