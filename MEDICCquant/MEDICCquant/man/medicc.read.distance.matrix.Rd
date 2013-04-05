\name{medicc.read.distance.matrix}
\alias{medicc.read.distance.matrix}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
  Reads a MEDICC distance matrix from file
}
\description{
  This function takes a filename/path to a MEDICC distance matrix as
  argument and returns the matrix in a numerical matrix format.
}
\usage{
medicc.read.distance.matrix(filename)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{filename}{
    The MEDICC input file
}
}
\details{
%%  ~~ If necessary, more details than the description above ~~
}
\value{
  A numerical matrix containing the MEDICC distances.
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
function (filename)
{
    return(as.matrix(read.table(filename, row.names = 1, skip = 1)))
  }
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
