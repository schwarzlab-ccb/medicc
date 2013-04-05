\name{medicc.robust.com}
\alias{medicc.robust.com}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
  Robust center of mass (COM)
}
\description{
  This function computes the robust center of mass for a set of points.
}
\usage{
medicc.robust.com(X)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{X}{
    A n times m matrix specifying the coordinates of the n points in m dimensions.
}
}
\details{
  The robust COM is computed by calculating the geometric mean, i.e. the
  empirical mean for each coordinate seperately, and then recomputing
  the same after leaving out the point with the largest euclidean
  distance to the original COM.
}
\value{
  Coordinates of the robust COM.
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
function (X)
{
    if (nrow(X) < 3)
        return(apply(X, 2, mean))
    com = apply(X, 2, mean)
    leave.out = which.max(as.matrix(dist(rbind(com, X)))[1, ]) -
        1
    return(apply(X[-leave.out, , drop = F], 2, mean))
  }
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
