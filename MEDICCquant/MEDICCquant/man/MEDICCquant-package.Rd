\name{MEDICCquant-package}
\alias{MEDICCquant-package}
\alias{MEDICCquant}
\docType{package}
\title{
MEDICCquant -- Minimum Event Distance for Intra-tumour Copynumber
Comparisons quantification tools
}
\description{
MEDICCquant reads dissimilarity matrices produced by the MEDICC software
to quantify the degree of clonal expansion. It further provides
principal component analysis functionality and generates
positive-semidefinite kernel matrices from the input to allow
application of arbitrary machine learning algorithms.
}
\details{
\tabular{ll}{
Package: \tab MEDICCquant\cr
Type: \tab Package\cr
Version: \tab 1.0\cr
Date: \tab 2013-01-22\cr
License: \tab GPL \cr
}
Read MEDICC disimilarity matrices using the \emph{read.medicc.distance}
function.\cr
Determine the degree of clonal expansion using the
\emph{clonal.expansion} function.\cr
Compute PCA on a MEDICC input using the \emph{medicc.princomp} function.\cr
For application of user-defined machine learning algorithms MEDICCquant
provides a \emph{medicc.dist.to.kernmat} routine.
}
\author{
  Roland F Schwarz (rfs32@cam.ac.uk)
  European Bioinformatics Institute
  University of Cambridge
}

\references{
  Schwarz et al. 2010 -- Evolutionary distance in the twilight
  zone. PlOS ONE.
}
\keyword{ package }
\seealso{
}
\examples{
lowce=read.medicc.distance("examples/lowce.dist")
highce=read.medicc.distance("examples/highce.dist")

clonal.expansion(lowce)
clonal.expansion(highce)
}
