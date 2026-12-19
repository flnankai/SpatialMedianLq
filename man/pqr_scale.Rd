\name{pqr_scale}
\alias{pqr_scale}
\title{Pairwise Quantile Residual Scales}
\description{Estimate column scales from all unordered pairs of observations.}
\usage{pqr_scale(x, normalize = TRUE)}
\arguments{
\item{x}{A finite numeric matrix or data frame with at least two rows.}
\item{normalize}{Divide all scales by their root mean square.}
}
\details{
The scale is the absolute pairwise difference of rank
\eqn{\lceil n(n-1)/4\rceil} in ascending order. For an even number
of pairs this selects the lower middle value. Normalized scales must
all be positive. Squared normalized scales are the diagonal entries
of the estimated scale matrix.
}
\value{A numeric vector of length \code{ncol(x)}.}
\seealso{\code{\link{spatial_test}}}
\examples{
x <- cbind(a = c(1, 2, 4, 7), b = c(2, 4, 8, 14))
pqr_scale(x, normalize = FALSE)
mean(pqr_scale(x)^2)
}
