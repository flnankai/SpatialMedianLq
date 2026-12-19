\name{run_simulation}
\alias{run_simulation}
\alias{simulation_design}
\title{Simulate Null and Alternative Designs for Nine Tests}
\description{
Load the 54 designs used in the manuscript and recompute selected
designs or the full Monte Carlo experiment.
}
\usage{
simulation_design()

run_simulation(design = simulation_design()[1L, , drop = FALSE],
               reps = NULL, B = NULL, alpha = 0.05, keep = FALSE)
}
\arguments{
\item{design}{A nonempty data frame as returned by \code{simulation_design}.}
\item{reps}{Optional positive integer replacing the replication count
in each selected row.}
\item{B}{Optional positive integer replacing the number of flips per sample.}
\item{alpha}{Rejection threshold for each test.}
\item{keep}{Keep the individual p-values in a list of matrices.}
}
\details{
Each row specifies sample size \code{n}, dimension \code{p}, support
size \code{s} (zero for the null), error law \code{law}, AR(1)
correlation \code{rho}, signal \code{energy}, \code{reps}, \code{B}
and the starting \code{seed}. The laws are \code{N} for Gaussian,
\code{t3} for a multivariate t with three degrees of freedom and
\code{mix} for a Gaussian scale mixture with a 10 percent chance
of a threefold scale. Marginal scale factors grow linearly from one
to three. Nonzero shifts before scaling have independent random
signs and magnitude \eqn{\sqrt{e\sqrt{p}/(ns)}} for energy \eqn{e}.
All methods share the observations and row signs.

The default runs the first design only. Each complete design uses
2,000 replications. For a short run, set \code{reps} explicitly.
}
\value{
\code{simulation_design()} returns a data frame. \code{run_simulation()}
appends nine rejection proportions on the scale from zero to one.
With \code{keep = TRUE} the returned list contains this result in
\code{rates}, a list of replicate p-value matrices in \code{p.value}
and the level \code{alpha}.
}
\seealso{\code{\link{paper_results}}, \code{\link{plot_power}}}
\examples{
d <- simulation_design()
run_simulation(d[1:2, ], reps = 2, B = 19)
}
