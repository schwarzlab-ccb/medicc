\name{medicc.princomp}
\alias{medicc.princomp}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
  Computes a principal component analysis on a MEDICC distance matrix.
}
\description{
  This function computes the PCA on a MEDICC distance matrix and returns
  the rotated values, i.e. the points in the new space.
}
\usage{
medicc.princomp(D)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{D}{
    The MEDICC distance matrix.
}
}
\details{
%%  ~~ If necessary, more details than the description above ~~
}
\value{
  A numerical matrix of coordinates of the points in the new coordinate system.
}
\references{
%% ~put references to the literature/web site here ~
}
\author{
Roland F Schwarz <rfs32@cam.ac.uk>
}
\note{
%%  ~~further notes~~
}

%% ~Make other sections like Warning with \section{Warning }{....} ~

\seealso{
%% ~~objects to See Also as \code{\link{help}}, ~~~
}
\examples{
##---- Should be DIRECTLY executable !! ----
##-- ==>  Define data, use random,
##--	or do  help(data=index)  for the standard data sets.

## The function is currently defined as
function (D)
{
    Kdist = medicc.dist.to.kernmat(D)
    KPCA = kpca(Kdist)
    return(rotated(KPCA))
  }
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
