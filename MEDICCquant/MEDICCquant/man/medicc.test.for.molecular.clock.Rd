\name{medicc.test.for.star.topology}
\alias{medicc.test.for.star.topology}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
  Test for molecular clock
}
\description{
  This function tests for the null hypothesis that the evolutionary
  process underlying a given MEDICC distance matrix follows the
  molecular clock hypothesis. This is assessed by testing against the
  null that the total branch lengths from the root to all terminal nodes
  are identical.
}
\usage{
medicc.test.for.star.topology(D, diploid=0)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{D}{
    The MEDICC distance matrix.
  }
  \item{diploid}{
    Index of the row (and column) that represents the diploid. If <= 0,
    the function searches for the string "diploid" in the rownames of
    the matrix.
  }
}
\details{
%%  ~~ If necessary, more details than the description above ~~
}
\value{
  The p-value of the test.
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
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
