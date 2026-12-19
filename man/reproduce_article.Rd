\name{reproduce_article}
\alias{reproduce_article}
\alias{reproduce_simulations}
\alias{reproduce_empirical}
\alias{paper_report}
\title{Export or Reproduce the Article Tables and Power Figure}
\description{
Read the archived results, run a short example or recompute the article
using the published design. Select the simulation experiment or the
paired cohort analysis independently. Use \code{paper_report} to export
the complete archive without simulation or resampling.
}
\usage{
paper_report(output_dir)

reproduce_simulations(mode = c("reference", "quick", "full"),
                      output_dir = NULL, workers = 1L,
                      experiment = c("both", "size", "power"))

reproduce_empirical(mode = c("reference", "quick", "full"),
                    output_dir = NULL, workers = 1L,
                    cohort = c("GSE48023", "GSE48018"),
                    analysis = c("both", "full", "subsets"))

reproduce_article(mode = c("reference", "quick", "full"),
                  output_dir = NULL, workers = 1L)
}
\arguments{
\item{mode}{The default \code{"reference"} reads the installed summaries.
Use \code{"quick"} for a small run or \code{"full"} for the original
designs and seeds.}
\item{output_dir}{A directory for CSV files and, when power is included,
a PDF of Figure 1. The functions create missing directories and replace
files of the same name. Use a separate directory for each run.
The reproduction functions return results in memory when this is \code{NULL}.}
\item{workers}{Number of local R processes for simulation designs,
full cohorts and subset sizes. The reference mode and the separate
asymptotic FJLL experiment run in the calling session.}
\item{experiment}{Select both simulation experiments, size (Table 1)
or power (Figure 1).}
\item{cohort}{One or both GEO accessions, in the desired output order.}
\item{analysis}{Select both empirical analyses, the full samples
(Table 2) or the nested subsets (Table 3). This selection is independent
of the computation mode.}
}
\details{
The size and power experiments use the null and nonzero support rows
of \code{\link{simulation_design}}, respectively. A quick run uses
two replications and 19 sign flips per design. A full run uses
2,000 replications and 199 flips per design.

The empirical analyses use the installed day-14 minus baseline matrices
from \code{\link{geo_pairs}}. The quick run uses 99 flips per full
cohort and three draws with 19 flips at each subset size. The full run
uses 49,999 flips per full cohort and 10,000 draws with 199 flips at
each size from 20 through 50 in steps of five. The full-sample seed is
74921538 and the initial subset seed is 98102126.

The nine methods in the tables and figure use common sign flips.
\code{reproduce_article} also includes the separate asymptotic
comparison from \code{\link{reproduce_fjll}}. Full runs can take hours.
The reference implementation used GNU libstdc++ on Linux. Random draws
and permutations can vary across C++ standard libraries.
}
\value{
\code{paper_report} returns a named character vector of paths to the
five CSV files and the figure PDF (key \code{figure1}).

The reproduction functions return named lists containing the selected
data frames. If files are written, \code{attr(result, "files")} gives
their paths.
\describe{
\item{\code{table1}}{Size in percent, written to \file{Table1_Size.csv}.}
\item{\code{power}}{Power as proportions, written to \file{Fig1_Power.csv}
and plotted in \file{Fig1_Power.pdf}.}
\item{\code{table2}}{Full-cohort p-values in \file{Table2_Full.csv}.}
\item{\code{table3}}{Subset rejection percentages in \file{Table3_Rates.csv}.}
\item{\code{fjll}}{Asymptotic FJLL counts and percentages in
\file{FJLL_asymptotic_size.csv}.}
}
}
\seealso{\code{\link{paper_results}}, \code{\link{run_simulation}},
\code{\link{spatial_test}}, \code{\link{subsample_test}},
\code{\link{plot_power}}}
\examples{
paths <- paper_report(tempfile("article-"))
paths[["figure1"]]
size <- reproduce_simulations(experiment = "size")
cohort <- reproduce_empirical(cohort = "GSE48018", analysis = "full")
cohort$table2
\dontrun{
reproduce_simulations("quick", "output/quick", workers = 2)
reproduce_empirical("full", "output/empirical", workers = 2)
reproduce_article("full", "output/article", workers = 4)
}
}
