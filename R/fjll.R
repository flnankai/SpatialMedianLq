reproduce_fjll <- function(mode = c("reference", "quick", "full"), output_dir = NULL) {
    mode <- match.arg(mode)
    if (mode == "reference") {
        path <- system.file("extdata", "fjll_asymptotic.csv",
                            package = "SpatialMedianLq", mustWork = TRUE)
        tab <- utils::read.csv(path, stringsAsFactors = FALSE)
    } else {
        d <- simulation_design()
        d <- d[d$s == 0, , drop = FALSE]
        if (mode == "quick") d$reps <- 2L
        tab <- d[c("n", "p", "rho", "law", "seed", "reps")]
        tab$rejections <- vapply(seq_len(nrow(d)), function(j) {
            .fjll_rejections(d[j, ])
        }, numeric(1L))
        tab$size_percent <- 100 * tab$rejections / tab$reps
        rownames(tab) <- NULL
    }
    if (!is.null(output_dir)) .write_report(list(fjll = tab), output_dir)
    tab
}

# Native mode 3 uses the simulation sample stream without generating signs.
.fjll_rejections <- function(row) {
    law <- match(row$law, c("N", "t3", "mix")) - 1L
    spec <- c(3, row$n, row$p, row$B, row$seed, 1, 0, law, row$rho, row$energy)
    p <- vapply(seq_len(row$reps), function(i) {
        arg <- spec
        arg[5L] <- row$seed + (i - 1L)
        .Call(C_spatial_median_lq, NULL, arg)[1L, 1L]
    }, numeric(1L))
    stopifnot(all(is.finite(p)), all(p >= 0 & p <= 1))
    sum(p < 0.05)
}
