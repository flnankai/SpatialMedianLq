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

Use \code{\link{paper_results}} to inspect the stored results and
\code{\link{plot_power}} to draw Figure 1. Use
\code{\link{run_simulation}} and \code{\link{subsample_test}} for
new Monte Carlo samples. The installed script \code{reproduce.R}
accepts a mode, an output directory and an optional worker count.
Run it with \code{Rscript} using \code{archive} to verify the stored
ranks and write the reference results, \code{quick} for a small test,
\code{cohorts} for both full applications or \code{full} for the
entire study. Both full modes may take several hours.

The separate script \code{check_fjll.R} reproduces the original
asymptotic calibration under the 18 null designs, with an optional
CSV output path. It compares the counts and percentages with the
installed reference data. All nine methods in the main simulations
use the shared sign flips.

The randomization code uses a local C++17 generator. Fixed seeds
reproduce the same results within the same runtime. Differences in
C++ standard libraries may affect random permutations between systems.
}
\examples{
library(SpatialMedianLq)
x <- geo_pairs("GSE48023")
spatial_test(x[1:25, ], B = 19, seed = 42, compare = TRUE)
script <- system.file("scripts", "reproduce.R", package = "SpatialMedianLq")
\dontrun{
system2(file.path(R.home("bin"), "Rscript"),
        c(shQuote(script), "archive", "reference"))
}
}
