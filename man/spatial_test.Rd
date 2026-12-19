\name{spatial_test}
\alias{spatial_test}
\alias{print.spatial_median_lq}
\alias{as.data.frame.spatial_median_lq}
\title{Higher-Order Spatial Median Tests of a High-Dimensional Center}
\description{
Test a specified center with powers of a studentized spatial median
using pairwise quantile residual (PQR) scales. The null assumes independent
rows symmetric about the specified center.
}
\usage{
spatial_test(x, mu = 0, B = 999L, seed = NULL, compare = FALSE,
             alpha = 0.05)

\method{print}{spatial_median_lq}(x, ...)

\method{as.data.frame}{spatial_median_lq}(x, row.names = NULL,
                                       optional = FALSE, ...)
}
\arguments{
\item{x}{A finite numeric matrix or numeric data frame with independent
observations in rows and at least two variables in columns. For the
S3 methods, an object returned by \code{spatial_test}.}
\item{mu}{A null center supplied as a scalar or one value per column.}
\item{B}{Positive integer giving the number of random sign vectors.}
\item{seed}{A nonnegative integer up to \eqn{2^{53}-1}. If \code{NULL},
one seed is drawn from R's random number generator.}
\item{compare}{Include ZWS, HXWP and the sign-calibrated FJLL comparison.
The minimum sample size is six with these comparisons and three otherwise.}
\item{alpha}{Test level strictly between zero and one.}
\item{row.names, optional}{Arguments passed to \code{as.data.frame}.}
\item{...}{Additional arguments to the corresponding data frame method.}
}
\details{
Subtract \code{mu} before randomizing. The observed sample and all
\code{B} row sign changes share one set of signed observations across
the tests. Every draw has a new PQR fit. The spatial median uses inverse
distance weights in the rescaled coordinates. Its studentized coordinate
is \eqn{T_j = \sum_i w_i X_{ij}/\sqrt{\sum_i w_i^2 X_{ij}^2}}.
The first four statistics are the sums of powers 2, 4 and 6, and the
largest squared coordinate. All spatial median scores for a draw are zero
if any PQR scale, fitted distance or score denominator is zero or the
median is nonunique. When an observation equals the null center, a
subgradient check determines whether it is the median. Otherwise a
modified Weiszfeld step moves the initial estimate away from that point.
\code{C2inf} and \code{C246inf} average cotangents of mid-rank fractions
for the two endpoints and for all four tests. The combined score is
ranked again. Every ranking uses its own randomized tie order.

ZWS and HXWP rank the unstudentized U-statistics of orders two and six
over the common sign flips, using spatial signs and raw observations,
respectively. FJLL combines
the sum and the maximum of standardized sample means. These three
methods report the smaller marginal rank fraction as their statistic,
with small values more extreme. The final p-value calibrates that
minimum by its rank among the same signed draws. All reported p-values
use the observed rank divided by \code{B + 1}. Some comparison tests
require nonzero rows and positive sample variances.

Explicit seeds initialize a local Mersenne Twister engine. They leave
R's random state unchanged. Shuffling and normal generation can differ
between C++ standard libraries.
}
\value{
An object of class \code{spatial_median_lq}. The \code{results} data frame
contains the method, observed statistic, p-value and decision at
\code{alpha}. The named vector \code{p.value} gives direct access to
the p-values. The named vectors \code{statistic} and \code{reject}
give the observed statistics and logical decisions in the same order.
The \code{as.data.frame} method extracts the results table.
The object also records \code{n}, \code{p}, \code{B},
\code{seed}, \code{alpha} and \code{mu}. Printing returns it invisibly.
}
\references{
Zhao, P., Zhang, X. and Feng, L. Higher-Order Aggregation of Spatial Medians for
High-Dimensional Location Testing. Manuscript.
}
\seealso{\code{\link{pqr_scale}}, \code{\link{subsample_test}}}
\examples{
set.seed(42)
x <- matrix(rnorm(30 * 50), nrow = 30)
fit <- spatial_test(x, B = 99, seed = 30, compare = TRUE)
fit
fit$p.value["C246inf"]
as.data.frame(fit)
}
