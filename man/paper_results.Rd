\name{paper_results}
\alias{paper_results}
\title{Reference Results for the Spatial Median Tests}
\description{
Read the numerical results used in the three tables and the power figure
of the accompanying paper. The reference data ship with the package and
can be read offline without running new simulations.
}
\usage{
paper_results()
}
\value{
A named list of four data frames. Each frame contains the nine columns
\code{L2}, \code{L4}, \code{L6}, \code{Linf}, \code{C2inf},
\code{C246inf}, \code{ZWS}, \code{HXWP} and \code{FJLL}.
\describe{
  \item{\code{table1}}{Empirical sizes in percent for 18 null settings.
  The design columns are \code{n}, \code{p}, \code{rho} and \code{Distribution}.}
  \item{\code{table2}}{Unadjusted randomization p-values for the full
  \code{cohort} of \code{n} paired participants in each of GSE48023
  and GSE48018, using 49,999 sign flips.}
  \item{\code{table3}}{Rejection frequencies in percent at the 5 percent
  level for each \code{cohort} and subset size \code{n}. Each row uses
  10,000 subsets and 199 sign flips per subset.}
  \item{\code{power}}{Empirical power as proportions for each error
  distribution (\code{law}) and number of nonzero coordinates (\code{s}).
  This frame provides the input to \code{\link{plot_power}}.}
}
}
\details{
The first four methods are individual spatial median tests. The next
two combine the endpoint tests or all four tests, respectively. All
nine procedures, including FJLL, use sign-flip calibration.
Each simulated setting uses 2,000 replications at the 5 percent level.
}
\examples{
ref <- paper_results()
ref$table2
subset(ref$table3, cohort == "GSE48018" & n == 25)
}
