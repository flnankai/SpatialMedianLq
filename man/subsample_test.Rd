\name{subsample_test}
\alias{subsample_test}
\title{Rejection Frequencies on Nested Random Subsets}
\description{Compare all nine tests on shared subsets of participants.}
\usage{
subsample_test(x, sizes = seq(20L, 50L, 5L), reps = 10000L, B = 199L,
               seed = 98102126, alpha = 0.05, keep = FALSE)
}
\arguments{
\item{x}{Numeric matrix or data frame, centered at the proposed null.
Rows are independent observations, columns are variables.}
\item{sizes}{Distinct integers from six through the number of rows.}
\item{reps}{Number of independent permutations for each size.}
\item{B}{Number of random sign changes per subset.}
\item{seed}{Nonnegative integer starting seed. Use the same seed to
obtain nested samples across calls with different sizes.}
\item{alpha}{Rejection threshold for each p-value.}
\item{keep}{Return the p-values for individual draws as well.}
}
\details{
Each permutation supplies its first \code{n} observations without
replacement for each requested size. A given subset uses the same
sign vectors for every test. A seed offset of \code{k} skips the
first \code{k} draws. These frequencies describe resampling within
the observed data. The defaults reproduce the study design.
}
\value{
A data frame with column \code{n} and nine rejection frequencies in
percent. If \code{keep = TRUE}, a list containing this frame in
\code{rates}, a named list of matrices in \code{p.value}, and
\code{seed}, \code{B}, \code{reps} and \code{alpha}.
}
\seealso{\code{\link{spatial_test}}, \code{\link{geo_pairs}}}
\examples{
subsample_test(geo_pairs(), sizes = c(20, 25), reps = 3, B = 19)
}
