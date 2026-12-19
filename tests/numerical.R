library(SpatialMedianLq)
# A zero observation need not be the spatial median.
components <- function(x) {
    spatial_test(x, B = 31, seed = 42)$results$statistic[1:4]
}
square <- rbind(c(0, 0), c(2, 0), c(0, 2), c(2, 2))
stopifnot(isTRUE(all.equal(components(square), c(4, 8, 16, 2), tolerance = 1e-7)),
          isTRUE(all.equal(components(sweep(square, 2, c(10, -.05), "*")),
                           c(4, 8, 16, 2), tolerance = 1e-7)))
# A median at a data point and a nonunique median both give zero scores.
at_zero <- square
at_zero[4, ] <- -at_zero[4, ]
line <- cbind(2:5, 2 * (2:5))
stopifnot(all(components(at_zero) == 0), all(components(line) == 0),
          all(components(sweep(line, 2, c(0, 1), "+")) == 0))

x <- geo_pairs("GSE48023")[1:23, 1:16]
k <- ceiling(choose(nrow(x), 2) / 2)
q <- apply(x, 2, function(v) sort(as.numeric(stats::dist(v)))[k])
stopifnot(isTRUE(all.equal(q, pqr_scale(x, FALSE))),
          abs(mean(pqr_scale(x)^2) - 1) < 1e-12)
v <- spatial_test(x, B = 63, seed = 234, compare = TRUE)
w <- spatial_test(sweep(x, 2, rep(c(10, -2, .5, 1), 4), "*"), B = 63, seed = 234)
stopifnot(identical(as.data.frame(v), v$results),
          identical(names(v$statistic), names(v$p.value)),
          identical(names(v$reject), names(v$p.value)),
          identical(unname(v$statistic), v$results$statistic),
          identical(unname(v$reject), v$results$reject))
stopifnot(all(w$p.value == v$p.value[1:6]),
          all(v$p.value * 64 == round(v$p.value * 64)),
          all(v$p.value > 0), all(v$p.value <= 1),
          all(v$results$reject == (v$p.value <= .05)))
y <- sweep(x, 2, q, "/")
center <- numeric(ncol(x))
for (it in seq_len(2000)) {
    weights <- 1 / sqrt(rowSums(sweep(y, 2, center, "-")^2))
    next_center <- colSums(y * weights) / sum(weights)
    if (max(abs(next_center - center)) < 1e-13) break
    center <- next_center
}
t2 <- colSums(x * weights)^2 / colSums((x * weights)^2)
ref <- c(sum(t2), sum(t2^2), sum(t2^3), max(t2))
stopifnot(isTRUE(all.equal(ref, v$results$statistic[1:4], tolerance = 1e-7)))
stopifnot(identical(spatial_test(x + 3, mu = 3, B = 63, seed = 234)$p.value,
                    w$p.value))
u <- subsample_test(x, c(10, 12), reps = 4, B = 19, seed = 52, keep = TRUE)
stopifnot(all(unlist(u$rates[2, -1]) == 100 * colMeans(u$p.value[[2]] <= .05)),
          identical(u$p.value[[1]][3:4, ],
                    subsample_test(x, 10, reps = 2, B = 19, seed = 54,
                                   keep = TRUE)$p.value[[1]]))
d <- simulation_design()
stopifnot(nrow(d) == 54L, sum(d$s == 0) == 18L,
          identical(dim(geo_pairs("GSE48018")), c(105L, 346L)))
a <- run_simulation(d[c(1, 4, 25), ], reps = 2, B = 19)
stopifnot(identical(a, run_simulation(d[c(1, 4, 25), ], reps = 2, B = 19)),
          all(a$C246inf >= 0 & a$C246inf <= 1))
stopifnot(inherits(try(spatial_test(x, B = 0), silent = TRUE), "try-error"),
          inherits(try(spatial_test(x, mu = c(1, 2)), silent = TRUE), "try-error"),
          inherits(try(spatial_test(x * NA_real_), silent = TRUE), "try-error"))
ref <- paper_results()
raw <- readRDS(system.file("extdata", "subset_ranks.rds", package = "SpatialMedianLq"))
for (i in seq_len(nrow(ref$table3))) {
    row <- ref$table3[i, ]
    a <- raw[[row$cohort]][[as.character(row$n)]]
    ranks <- matrix(as.integer(a), nrow = nrow(a))
    stopifnot(identical(colnames(a), names(row)[-c(1, 2)]),
              nrow(ranks) == 10000L, ncol(ranks) == 9L,
              all(colSums(ranks <= 10) / 100 == unlist(row[-c(1, 2)])))
}
