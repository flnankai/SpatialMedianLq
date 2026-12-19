\name{reproduce_fjll}
\alias{reproduce_fjll}
\title{Reproduce the FJLL Size Results with Asymptotic Calibration}
\description{
Load or simulate the FJLL rejection rates discussed after Table 1 for
the 18 null designs.
}
\usage{
reproduce_fjll(mode = c("reference", "quick", "full"), output_dir = NULL)
}
\arguments{
\item{mode}{The default \code{"reference"} reads the stored CSV without
simulation. Use \code{"quick"} for two replications per design or
\code{"full"} for the original 2,000 replications per design.}
\item{output_dir}{Optional directory for \file{FJLL_asymptotic_size.csv}.
The default \code{NULL} writes no file.}
}
\details{
This comparison uses the asymptotic calibration of Feng et al. (2024,
Section 3.1) and counts p-values strictly below 0.05. The tables and
Figure 1 use sign-flip calibration. Both simulation modes use the
original starting seeds. The reference runs used GNU libstdc++ on Linux.
Other C++ libraries may produce different draws with the same seeds.
}
\value{
A data frame with one row per design, sample size \code{n}, dimension
\code{p}, correlation \code{rho}, error distribution \code{law}, starting
\code{seed}, replication count \code{reps}, rejection count
\code{rejections} and rejection percentage \code{size_percent}.
}
\seealso{\code{\link{simulation_design}}, \code{\link{run_simulation}}}
\examples{
reproduce_fjll()
}
