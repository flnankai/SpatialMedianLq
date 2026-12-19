# Usage after installation: Rscript check_fjll.R [output.csv]
# Recreate the null settings of Table 1 with the original FJLL calibration
# (Feng et al., 2024, Section 3.1). The FJLL column in the paper's tables
# uses sign flips. This separate check uses the same simulated samples.
library(SpatialMedianLq)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply at most one output file.")
out <- if (length(args)) args[[1L]] else "FJLL_asymptotic_size.csv"
ref <- utils::read.csv(system.file("extdata", "fjll_asymptotic.csv",
                                   package = "SpatialMedianLq", mustWork = TRUE),
                       stringsAsFactors = FALSE)
d <- simulation_design()
d <- d[d$s == 0, , drop = FALSE]
design <- c("n", "p", "rho", "law", "seed", "reps")
stopifnot(nrow(d) == 18L, sum(d$reps) == 36000L,
          isTRUE(all.equal(d[design], ref[design], check.attributes = FALSE)))

# Native mode 3 regenerates the data using the same stream as mode 2 in
# run_simulation(). No signs are generated. The two return values are
# the asymptotic combined p-value and the smaller marginal p-value.
engine <- get("C_spatial_median_lq", envir = asNamespace("SpatialMedianLq"), inherits = FALSE)
alpha <- 0.05
counts <- vapply(seq_len(nrow(d)), function(j) {
    row <- d[j, ]
    law <- match(row$law, c("N", "t3", "mix")) - 1L
    spec <- c(3, row$n, row$p, row$B, row$seed, 1, 0, law, row$rho, row$energy)
    p <- vapply(seq_len(row$reps), function(i) {
        arg <- spec
        arg[5L] <- row$seed + (i - 1L)
        .Call(engine, NULL, arg)[1L, 1L]
    }, numeric(1L))
    stopifnot(all(is.finite(p)), all(p >= 0 & p <= 1))
    sum(p < alpha)
}, numeric(1L))

tab <- d[design]
tab$rejections <- counts
tab$size_percent <- 100 * counts / tab$reps
utils::write.csv(tab, out, row.names = FALSE)
if (!isTRUE(all.equal(tab, ref, check.attributes = FALSE))) {
    stop("Results differ from the GNU libstdc++ reference. See ", out,
         ". Other C++ libraries can generate different random draws.")
}
message("All 18 null settings matched the reference. Results saved to ", out)
