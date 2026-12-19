\name{SpatialMedianLq-package}
\alias{SpatialMedianLq-package}
\alias{SpatialMedianLq}
\docType{package}
\title{Higher-Order Lq Norm Tests Based on the Spatial Median}
\description{
The tests use the second, fourth, sixth and maximum norms of a
studentized spatial median. The four-norm test combines the component
p-values with a Cauchy statistic calibrated by common sign flips.

Companion to the manuscript by Ping Zhao, Xiaoxu Zhang and Long Feng.
Use \code{\link{spatial_test}} for a new sample and
\code{\link{pqr_scale}} to inspect the marginal scales.
}
\details{
The package includes the two paired matrices in \code{\link{geo_pairs}}.
For a nonzero null center, pass \code{mu} to \code{spatial_test}.
Use \code{compare = TRUE} to add ZWS, HXWP and FJLL.
ZWS and HXWP rank unstudentized U-statistics over the common sign flips.
The two adaptive spatial median tests are named \code{C2inf} for
the two endpoints and \code{C246inf} for the four-component test.

Use \code{\link{paper_report}} to write the archived tables and
figure to a directory. Use \code{\link{paper_results}} to access the
data frames and \code{\link{plot_power}} to draw Figure 1 in R.

\code{\link{reproduce_simulations}} selects size or power and
\code{\link{reproduce_empirical}} selects cohorts and subset analyses.
\code{\link{reproduce_article}} combines these with the separate
asymptotic comparison in \code{\link{reproduce_fjll}}. All four
functions read stored results by default. Use \code{mode = "quick"}
to exercise the workflow or \code{mode = "full"} for the article
settings. For a custom experiment, see \code{\link{run_simulation}}
and \code{\link{subsample_test}}.

The randomization code uses a local C++17 generator. Fixed seeds
reproduce the same results within the same runtime. Differences in
C++ standard libraries may affect random permutations between systems.
}
\examples{
x <- geo_pairs("GSE48023")
fit <- spatial_test(x[1:25, ], B = 19, seed = 42, compare = TRUE)
fit$p.value["C246inf"]
reproduce_simulations(experiment = "size")$table1
reproduce_empirical(analysis = "full")$table2
}
