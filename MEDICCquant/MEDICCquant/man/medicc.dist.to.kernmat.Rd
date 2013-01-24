\name{medicc.dist.to.kernmat}
\alias{medicc.dist.to.kernmat}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
  Converts a matrix of MEDICC distances to a positive-semidefinite
  kernel matrix.
}
\description{
%%  ~~ A concise (1-5 lines) description of what the function does. ~~
}
\usage{
medicc.dist.to.kernmat(D)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{D}{
    The MEDICC distance matrix
}
}
\details{

}
\value{
  The kernel matrix is returned in the \emph{kernlab} "kernelMatrix" format.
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
    mydist = D
    return(as.kernelMatrix(exp(-mydist/max(mydist))))
  }
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
