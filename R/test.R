.methods <- c("L2", "L4", "L6", "Linf", "C2inf", "C246inf", "ZWS", "HXWP", "FJLL")

.scalar <- function(x, key, lo, hi, integer = TRUE) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
        x < lo || x > hi || (integer && x != floor(x)))
        stop("Invalid ", key, ". Expected ",
             if (integer) "an integer" else "a number", " between ", lo,
             " and ", hi, ".", call. = FALSE)
    as.numeric(x)
}

.seed <- function(seed, reps = 1) {
    if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
    .scalar(seed, "seed", 0, 2^53 - reps)
}

.level <- function(alpha) {
    a <- .scalar(alpha, "alpha", 0, 1, FALSE)
    if (a == 0 || a == 1) stop("alpha must be strictly between 0 and 1.", call. = FALSE)
    a
}

.matrix_input <- function(x, n0 = 3L, p0 = 2L, mu = 0) {
    if (is.data.frame(x)) x <- as.matrix(x)
    if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x)) ||
        nrow(x) < n0 || ncol(x) < p0)
        stop("Supply a finite numeric matrix with at least ", n0,
             " rows and ", p0, " column(s).", call. = FALSE)
    if (!is.numeric(mu) || !is.null(dim(mu)) ||
        !length(mu) %in% c(1L, ncol(x)) || any(!is.finite(mu)))
        stop("mu must be a finite number or a vector of length ncol(x).", call. = FALSE)
    storage.mode(x) <- "double"
    if (length(mu) == 1L) x <- x - mu else x <- sweep(x, 2L, mu, "-")
    if (any(!is.finite(x))) stop("Non-finite centered observations.", call. = FALSE)
    x
}

pqr_scale <- function(x, normalize = TRUE) {
    x <- .matrix_input(x, n0 = 2L, p0 = 1L)
    if (!is.logical(normalize) || length(normalize) != 1L || is.na(normalize))
        stop("normalize must be TRUE or FALSE.", call. = FALSE)
    k <- ceiling(choose(nrow(x), 2) / 2)
    q <- apply(x, 2L, function(z) {
        distances <- as.numeric(stats::dist(z))
        sort.int(distances, partial = k)[k]
    })
    if (normalize) {
        if (any(!is.finite(q)) || any(q <= 0))
            stop("Positive finite pairwise scales are required for normalization.", call. = FALSE)
        q <- q / max(q)
        q <- q / sqrt(mean(q^2))
    }
    q
}

spatial_test <- function(x, mu = 0, B = 999L, seed = NULL, compare = FALSE,
                         alpha = 0.05) {
    if (!is.logical(compare) || length(compare) != 1L || is.na(compare))
        stop("compare must be TRUE or FALSE.", call. = FALSE)
    x <- .matrix_input(x, if (compare) 6L else 3L, mu = mu)
    B <- .scalar(B, "B", 1, 1e7)
    alpha <- .level(alpha)
    seed <- .seed(seed)
    out <- .Call(C_spatial_median_lq, x, c(0, nrow(x), ncol(x), B, seed, compare, 0, 0, 0, 0))
    tests <- .methods[seq_len(nrow(out))]
    result <- data.frame(method = tests, statistic = out[, 2L],
                         p.value = out[, 1L], reject = out[, 1L] <= alpha,
                         row.names = tests)
    structure(list(results = result, p.value = stats::setNames(out[, 1L], tests),
                   n = nrow(x), p = ncol(x), B = B, seed = seed,
                   alpha = alpha, mu = mu,
                   statistic = stats::setNames(result$statistic, tests),
                   reject = stats::setNames(result$reject, tests)),
              class = "spatial_median_lq")
}

print.spatial_median_lq <- function(x, ...) {
    cat("SpatialMedianLq: L2, L4, L6 and maximum norm tests\n")
    cat("n =", x$n, "  p =", x$p, "  sign flips =", x$B,
        "  level =", x$alpha, "  seed =", format(x$seed, scientific = FALSE), "\n\n")
    print(x$results, row.names = FALSE, ...)
    invisible(x)
}

as.data.frame.spatial_median_lq <- function(x, row.names = NULL, optional = FALSE, ...) {
    as.data.frame(x$results, row.names = row.names, optional = optional, ...)
}
