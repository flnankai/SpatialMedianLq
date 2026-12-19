\name{plot_power}
\alias{plot_power}
\title{Compare Power Across Support Sizes and Error Distributions}
\description{
Plot the four individual spatial median tests in the top row and the
five adaptive tests in the bottom row. Each column represents one
error distribution. The support size is displayed on a log scale.
}
\usage{
plot_power(power = paper_results()$power)
}
\arguments{
  \item{power}{A data frame with columns \code{law}, \code{s},
  \code{L2}, \code{L4}, \code{L6}, \code{Linf}, \code{C2inf},
  \code{C246inf}, \code{ZWS}, \code{HXWP} and \code{FJLL}.
  Include all three distributions, coded as \code{"N"} for Gaussian,
  \code{"t3"} for multivariate t with three degrees of freedom and
  \code{"mix"} for the normal mixture. Within each distribution,
  support sizes \code{s} must be distinct positive integers.
  Each method column must contain probabilities between zero and one.}
}
\details{
The default uses the simulation results in \code{\link{paper_results}}
at sample size 60, dimension 300 and correlation parameter 0.4.
Line segments connect adjacent support sizes without smoothing.
For a landscape figure, use a graphics device about 6.5 inches wide
and 4 inches high.
}
\value{
The input data frame, invisibly. The plot is drawn on the active
graphics device.
}
\examples{
plot_power()
}
