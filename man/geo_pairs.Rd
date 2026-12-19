\name{geo_pairs}
\alias{geo_pairs}
\title{Paired Gene Set Scores in Two Vaccination Cohorts}
\usage{
geo_pairs(cohort = "GSE48023")
}
\arguments{
  \item{cohort}{A GEO accession, either \code{"GSE48023"} (women, 2009--2010)
    or \code{"GSE48018"} (men, 2008--2009).}
}
\description{
Read the paired expression differences used for the two vaccination
cohorts. All required data are installed with the package.
}
\details{
The two cohorts share 346 gene sets from the BTM 2013 collection,
comprising 334 blood transcription modules and 12 cell-surface
signatures. Each entry is a participant's day-14 score minus
that participant's baseline score. Preprocessing averages normalized
probes within each gene, then averages the available distinct genes
within each gene set. There are 2,771 mapped genes in GSE48023
and 2,746 in GSE48018. The two cohorts use different microarray
platforms and should be analyzed separately.
}
\value{
A double matrix with participant IDs as row names and gene set names as
column names. GSE48023 has 95 rows and GSE48018 has 105 rows.
}
\source{
NCBI Gene Expression Omnibus,
\url{https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48023}
and \url{https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48018}.
The gene set definitions are from the BTM 2013 collection,
\url{https://github.com/shuzhao-li/BTM/blob/e973bf374956d40367487492d825de97f96ae095/BTM/btm2013.py}.
}
\references{
Franco, L. M. et al. (2013). Integrative genomic analysis of the human
immune response to influenza vaccination. \emph{eLife}, 2, e00299.
\doi{10.7554/eLife.00299}.

Li, S. et al. (2014). Molecular signatures of antibody responses derived
from a systems biology study of five human vaccines.
\emph{Nature Immunology}, 15, 195--204. \doi{10.1038/ni.2789}.
}
\seealso{\code{\link{prepare_pairs}}}
\examples{
women <- geo_pairs()
men <- geo_pairs("GSE48018")
stopifnot(identical(dim(women), c(95L, 346L)),
          identical(dim(men), c(105L, 346L)),
          identical(colnames(women), colnames(men)))
}
