\name{prepare_pairs}
\alias{prepare_pairs}
\title{Construct Paired Gene Set Differences from Normalized GEO Probe Data}
\usage{
prepare_pairs(expr, annotation, samples, cohort = "GSE48023")
}
\arguments{
  \item{expr}{Numeric matrix of normalized expression values. Rows must
    have distinct probe IDs and columns must have distinct sample IDs.
    The matrix may contain additional probes and time points.}
  \item{annotation}{A character vector of gene symbols named by probe ID
    or a data frame with columns \code{probe} and \code{symbol}.
    The GEO platform labels \code{ID} and \code{Gene symbol} (or
    \code{Gene.symbol}) are also accepted. Probe IDs must be unique.}
  \item{samples}{A data frame containing \code{gsm} (unique sample ID),
    \code{subject} (participant ID), and \code{day} (study day, with
    baseline coded 0 and follow-up coded 14). Each column of
    \code{expr} must have a matching \code{gsm}.}
  \item{cohort}{The accession identifying the measured genes in the
    gene set map. Use \code{"GSE48023"} for GPL10558 or
    \code{"GSE48018"} for GPL6947.}
}
\description{
Rebuild the paired data used in the paper from normalized probe
measurements, platform annotations, and participant records.
}
\details{
The function selects participants with one baseline and one day-14
sample. It retains probes whose symbols match the cohort's gene map
exactly and whose measurements are finite in every supplied sample.
Each mapped gene must have at least one such probe. Probes are averaged
within genes and the resulting gene scores are averaged within each
gene set. The function subtracts baseline from day 14. It applies no
further normalization or imputation.

The installed script \code{system.file("scripts", "prepare_geo.R",
package = "SpatialMedianLq")} reads local compressed series matrices and
platform annotations, uses the archived GEO sample metadata, and
checks both results against \code{\link{geo_pairs}}.
}
\value{
A double matrix with one row per complete participant in order of
participant ID, and 346 columns in the archived order of the gene sets.
}
\source{
NCBI GEO series GSE48023 and GSE48018. The matching platform annotations
are \url{https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL10558}
and \url{https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6947}.
}
\references{
Franco, L. M. et al. (2013). Integrative genomic analysis of the human
immune response to influenza vaccination. \emph{eLife}, 2, e00299.
\doi{10.7554/eLife.00299}.

Li, S. et al. (2014). Molecular signatures of antibody responses derived
from a systems biology study of five human vaccines.
\emph{Nature Immunology}, 15, 195--204. \doi{10.1038/ni.2789}.
}
\seealso{\code{\link{geo_pairs}}}
\examples{
# Synthetic data with one probe per gene in the GSE48023 mapping.
map <- utils::read.csv(system.file("extdata", "GSE48023_modules.csv.gz",
                                  package = "SpatialMedianLq"),
                       stringsAsFactors = FALSE)
symbols <- unique(unlist(strsplit(map$mapped_symbols, " ", fixed = TRUE)))
names(symbols) <- paste0("probe", seq_along(symbols))
x <- matrix(rep(c(1, 2, 4, 8), each = length(symbols)), ncol = 4L,
            dimnames = list(names(symbols), c("a0", "b0", "a14", "b14")))
meta <- data.frame(gsm = c("a0", "a14", "b0", "b14"),
                   subject = c("A", "A", "B", "B"), day = c(0, 14, 0, 14))
z <- prepare_pairs(x, symbols, meta)
stopifnot(all(z["A", ] == 3), all(z["B", ] == 6))
}
