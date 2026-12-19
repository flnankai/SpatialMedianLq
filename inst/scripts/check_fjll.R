# Rscript check_fjll.R [output.csv]
library(SpatialMedianLq)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply at most one output file.")
out <- if (length(args)) args[[1L]] else "FJLL_asymptotic_size.csv"

ref <- reproduce_fjll("reference")
d <- simulation_design()
d <- d[d$s == 0, , drop = FALSE]
design <- c("n", "p", "rho", "law", "seed", "reps")
stopifnot(nrow(d) == 18L, sum(d$reps) == 36000L,
          isTRUE(all.equal(d[design], ref[design], check.attributes = FALSE)))

tab <- reproduce_fjll("full")
utils::write.csv(tab, out, row.names = FALSE)
if (!isTRUE(all.equal(tab, ref, check.attributes = FALSE))) {
    stop("Results differ from the GNU libstdc++ reference. See ", out,
         ". Other C++ libraries can generate different random draws.")
}
message("All 18 null settings matched the reference. Results saved to ", out)
