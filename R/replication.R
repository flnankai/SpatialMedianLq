simulation_design <- function() {
    src <- system.file("extdata", "design.txt", package = "SpatialMedianLq", mustWork = TRUE)
    d <- utils::read.table(src, col.names = c("n", "p", "s", "law", "rho",
                              "energy", "reps", "B", "seed"))
    d$law <- c("N", "t3", "mix")[d$law + 1L]
    d
}

# Only the initial seed varies across repetitions. Every native call
# regenerates its sample or permutation before generating common signs.
.draws <- function(x, args, reps) {
    p <- vapply(seq_len(reps), function(i) {
        a <- args
        a[5L] <- args[5L] + (i - 1)
        .Call(C_spatial_median_lq, x, a)[, 1L]
    }, numeric(9L))
    dimnames(p) <- list(.methods, NULL)
    t(p)
}

subsample_test <- function(x, sizes = seq(20L, 50L, 5L), reps = 10000L, B = 199L,
                           seed = 98102126, alpha = 0.05, keep = FALSE) {
    x <- .matrix_input(x, 6L)
    if (!length(sizes) || !is.numeric(sizes) || anyDuplicated(sizes))
        stop("sizes must be distinct sample sizes.", call. = FALSE)
    sizes <- vapply(sizes, .scalar, numeric(1), key = "size", lo = 6, hi = nrow(x))
    reps <- .scalar(reps, "reps", 1, 1e7)
    seed <- .seed(seed, reps)
    B <- .scalar(B, "B", 1, 1e7)
    alpha <- .level(alpha)
    if (!is.logical(keep) || length(keep) != 1L || is.na(keep))
        stop("keep must be TRUE or FALSE.", call. = FALSE)
    raw <- if (keep) vector("list", length(sizes)) else NULL
    z <- matrix(0, length(sizes), length(.methods), dimnames = list(NULL, .methods))
    for (j in seq_along(sizes)) {
        p <- .draws(x, c(1, sizes[j], ncol(x), B, seed, 1, 0, 0, 0, 0), reps)
        z[j, ] <- 100 * colSums(p <= alpha) / reps
        if (keep) raw[[j]] <- p
    }
    rates <- data.frame(n = sizes, z, row.names = NULL)
    if (!keep) return(rates)
    names(raw) <- as.character(sizes)
    list(rates = rates, p.value = raw, seed = seed, B = B, reps = reps, alpha = alpha)
}

run_simulation <- function(design = simulation_design()[1L, , drop = FALSE],
                           reps = NULL, B = NULL, alpha = 0.05, keep = FALSE) {
    fields <- c("n", "p", "s", "law", "rho", "energy", "reps", "B", "seed")
    if (!is.data.frame(design) || !all(fields %in% names(design)) || !nrow(design))
        stop("Use a nonempty data frame with the columns from simulation_design().",
             call. = FALSE)
    d <- design[, fields, drop = FALSE]
    d$law <- as.character(d$law)
    if (!is.null(reps)) d$reps <- .scalar(reps, "reps", 1, 1e7)
    if (!is.null(B)) d$B <- .scalar(B, "B", 1, 1e7)
    alpha <- .level(alpha)
    if (!is.logical(keep) || length(keep) != 1L || is.na(keep))
        stop("keep must be TRUE or FALSE.", call. = FALSE)
    raw <- if (keep) vector("list", nrow(d)) else NULL
    z <- matrix(0, nrow(d), length(.methods), dimnames = list(NULL, .methods))
    for (j in seq_len(nrow(d))) {
        row <- d[j, ]
        n <- .scalar(row$n, "n", 6, 1e7)
        p <- .scalar(row$p, "p", 2, 1e7)
        s <- .scalar(row$s, "s", 0, p)
        law <- match(row$law, c("N", "t3", "mix")) - 1
        if (is.na(law)) stop("law must be N, t3 or mix.", call. = FALSE)
        rho <- .scalar(row$rho, "rho", -1, 1, FALSE)
        if (abs(rho) >= 1) stop("Absolute correlation must be below one.", call. = FALSE)
        energy <- .scalar(row$energy, "energy", 0, Inf, FALSE)
        R <- .scalar(row$reps, "reps", 1, 1e7)
        flips <- .scalar(row$B, "B", 1, 1e7)
        seed <- .seed(row$seed, R)
        a <- c(2, n, p, flips, seed, 1, s, law, rho, energy)
        probs <- .draws(NULL, a, R)
        z[j, ] <- colMeans(probs <= alpha)
        if (keep) raw[[j]] <- probs
    }
    rates <- data.frame(d, z, row.names = NULL)
    if (!keep) return(rates)
    list(rates = rates, p.value = raw, alpha = alpha)
}
