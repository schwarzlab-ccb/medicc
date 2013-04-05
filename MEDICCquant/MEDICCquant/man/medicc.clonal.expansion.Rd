\name{medicc.clonal.expansion}
\alias{medicc.clonal.expansion}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{Determines the degree of clonal expansion from a MEDICC distance matrix}
\description{
  Takes a MEDICC distance matrix as argument and returns a list
  specifying the degree of clonal expansion, the average distance
  between points and a PPP object from the spatstat package describing
  the point cloud.
}
\usage{
medicc.clonal.expansion(D, n = 30)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{D}{
    The MEDICC distance matrix
}
  \item{n}{
    Number of replicates when simulating the empirical distribution.
}
}
\details{
  The function removes all samples from the matrix whose rownames
  contain the word "diploid". This is to ensure that a, possibly
  artificial, diploid does not skew the CE coefficient. In case your
  diploid sample is named differently make sure to remove it manually
  before calling this function.
}
a\value{
  \item{ce.index}{The clonal expansion index, the higher the stronger
    the CE signal}
  \item{nsamples}{The number of samples in the analyzed dataset (after
    removal of diploids)}
  \item{avgdist}{The average pairwise distance between all distinct
    samples}
  \item{PPP}{The point cloud of samples in the form of a \emph{spatstat}
    PPP object}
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
function (D, n = 30)
{
    mydist = D
    if (any(is.na(mydist))) {
        warn("Matrix contained NA entries!")
        return(list(ce.index = NA, nsamples = NA, avgdist = NA,
            PPP = NA))
    }
    dip.idx = grep("diploid", rownames(mydist))
    mydist = mydist[-dip.idx, -dip.idx]
    Kdist = medicc.dist.to.kernmat(mydist)
    KPCA = kpca(Kdist)
    avgdist = sum(mydist)/2
    nsamples = nrow(Kdist)
    x = rotated(KPCA)[, 1]
    y = rotated(KPCA)[, 2]
    if (nrow(Kdist) < 4) {
        f = 2
    }
    else {
        f = 1.3/sqrt(1 - 4/nrow(Kdist))
    }
    PPP = ppp(x, y, window = ripras(x, y, shape = "rectangle",
        f = f))
    if (n >= 1) {
        pb = txtProgressBar(min = 0, max = n, style = 3)
        lstat.replic = sapply(1:n, function(x) {
            setTxtProgressBar(pb, x)
            ENV = suppressWarnings(spatstat::envelope(PPP, Lest,
                nsim = 19, nrank = 1, correction = "best", global = T,
                verbose = F))
            obstheo = abs(ENV$obs - ENV$theo)
            hitheo = abs(ENV$hi - ENV$theo)
            maxidx = which.max(obstheo)
            lstat = obstheo[maxidx]/hitheo[maxidx]
            return(lstat)
        })
        lstat = mean(lstat.replic)
        L.stats.all = lstat
    }
    else {
        L.stats.all = NA
    }
    return(list(ce.index = L.stats.all, nsamples = nsamples,
        avgdist = avgdist, PPP = PPP))
  }
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
