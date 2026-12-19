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
    reproduce_simulations("reference", out)
    reproduce_empirical("reference", out)
    message("Reference outputs written. Verified all 126 rates against 140,000 stored draws.")
}

replay <- function(mode, workers) {
    profile <- if (mode == "quick") "quick" else "full"
    results <- list()
    if (mode != "cohorts") {
        message("Recomputing the simulation designs.")
        results <- reproduce_simulations(profile, out, workers)
    }
    message("Recomputing full-cohort tests and nested subsets.")
    results <- c(results, reproduce_empirical(profile, out, workers))
    if (profile == "quick") {
        message("Short run complete. Use full mode for manuscript settings.")
        return(invisible(NULL))
    }
    for (nm in names(results)) {
        v <- results[[nm]]
        r <- ref[[nm]]
        fields <- setdiff(names(r), methods)
        stopifnot(isTRUE(all.equal(v[fields], r[fields], check.attributes = FALSE)))
        message(nm, " maximum absolute deviation from reference = ",
                max(abs(as.matrix(v[methods]) - as.matrix(r[methods]))))
    }
}
if (mode == "archive") archive() else replay(mode, workers)
