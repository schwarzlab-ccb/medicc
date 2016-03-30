medicc.read.distance.matrix = function(filename) {
  return(as.matrix(read.table(filename, row.names=1, skip=1)))
}

medicc.clonal.expansion=function(D, n=30){
  ## format distance matrix
  mydist=D
  if (any(is.na(mydist))) {
    warn("Matrix contained NA entries!")
    return(list(ce.index=NA, nsamples=NA, avgdist = NA, PPP = NA))
  }
  dip.idx = grep("diploid",rownames(mydist))
  if (length(dip.idx)>0) {
      mydist = mydist[-dip.idx,-dip.idx]
  }
  Kdist = medicc.dist.to.kernmat(mydist)
  KPCA=kpca(Kdist)

  avgdist = sum(mydist)/2
  nsamples =nrow(Kdist)

  x=rotated(KPCA)[,1]
  y=rotated(KPCA)[,2]
  if (nrow(Kdist)<4) {
    f=2
  } else {
    f=1.3/sqrt(1-4/nrow(Kdist))
  }
  PPP=ppp(x,y,window=ripras(x,y,shape="rectangle",f=f))

  ## compute envelope, nsim=19 is 5% alpha level according to http://www.csiro.au/files/files/p10ib.pdf
  if (n>=1) {
    pb=txtProgressBar(min=0,max=n, style=3)
    lstat.replic=sapply(1:n,function(x) {
      setTxtProgressBar(pb,x)
      ENV=suppressWarnings(spatstat::envelope(PPP, Lest, nsim=19, nrank=1,correction="best", global=T, verbose=F))
      obstheo=abs(ENV$obs-ENV$theo) ## distance observed <-> theoretical
      hitheo=abs(ENV$hi-ENV$theo) ## width of confidence bound around theoretical
      maxidx=which.max(obstheo)
      lstat = obstheo[maxidx] / hitheo[maxidx]
      return(lstat)
    })
    lstat = mean(lstat.replic)
    L.stats.all =lstat
  } else {
    L.stats.all=NA
  }
  return(list(ce.index=L.stats.all, nsamples=nsamples, avgdist = avgdist, PPP=PPP))
}

medicc.robust.com = function(X) { ## robust center of mass
  if (nrow(X)<3) return(apply(X,2,mean))
  com=apply(X,2,mean)
  leave.out=which.max(as.matrix(dist(rbind(com,X)))[1,])-1
  return(apply(X[-leave.out,,drop=F],2,mean))
}

medicc.princomp = function(D) {
  Kdist = medicc.dist.to.kernmat(D)
  KPCA=kpca(Kdist)
  return(rotated(KPCA))
}

medicc.dist.to.kernmat = function(D) {
  mydist=D
  return(as.kernelMatrix(exp(-mydist/max(mydist))))
}

medicc.test.for.star.topology = function(D) {
    Dtest = D ## use real distance matrices

    ## extract lower triangle matrix
    p=.lower.triangle(Dtest)

    ## set up |p| x |samples| matrix T of zeros and ones mapping branch lengths
    ## in a star topology setting to the pairwise distances (e.g. dist(a,b) = branch_a + branch_b)
    count=1
    T = matrix(data=0, nrow=length(p), ncol=nrow(Dtest))
    for (i in 1:(ncol(T)-1)) {
      for (j in (i+1):ncol(T)) {
        T[count,c(i,j)]=1
        count = count+1
      }
    }

    ## now find the optimal branch lengths b for our p
    Tinv=solve(t(T)%*%T)
    bopt=t(t(p) %*% T %*% Tinv)

    ## scale the residuals by the square root of their variance (their sd)
    ## the estimates p are normal distributed with mean t (time of divergence) and variance t.
    res=(T %*% bopt - p) / sqrt(p)
    res= t(res) %*% res

    ## the sum of squared residuals is therefore chisquare distributed with |p|-|samples| degrees
    ## of freedom. The "-|samples|" is because we optimize over the branch lengths (Tim Massingam,
    ## personal communication)
    prob=pchisq(res, df=length(p)-ncol(Dtest))

    return(1-prob) ## the p-value
}

medicc.test.for.molecular.clock = function(D, diploid=0) {
    suppressWarnings(if (is.na(D)) return(NA))

    ## extract distances from diploid
    idx = diploid
    if (diploid<=0) {
      idx=grep("diploid", rownames(D))
      if (length(idx)==0) {
        warning("Couldn't find diploid!")
        return(NA)
      }
    }
    p=D[idx,-idx] ## distances from diploid to all others but diploid


    ## scale the residuals by the square root of their variance (their sd)
    ## the estimates p are normal distributed with mean t (time of divergence) and variance t.
    res=(mean(p) - p) / sqrt(p)
    res= t(res) %*% res

    ## the sum of squared residuals is therefore chisquare distributed with |p| degrees
    ## of freedom. (Tim Massingam, personal communication)
    prob=pchisq(res, df=length(p))

    return(1-prob) ## the p-value
}

medicc.resample.distance.matrices = function(D, niter=100) {
  result = list()
  pb=txtProgressBar(min=0,max=niter,style=3)
  for (s in 1:niter) {
    setTxtProgressBar(pb,s)
    Dnew = as.matrix(D)
    for (i in 1:nrow(Dnew)) {
      for (j in 1:i) {
        Dnew[i,j] = rnorm(1, mean=Dnew[i,j], sd=sqrt(Dnew[i,j]))
        Dnew[j,i] = Dnew[i,j]
      }
    }
    Dnew[Dnew<0]=0
    Dnew=round(Dnew)
    Dnew = as.dist(Dnew)
    result[[s]] = Dnew
  }
  return(result)
}

medicc.write.distance.matrix = function(D, filename, strict.phylip.labels=TRUE) {
  text = .as.phylip.dist(D, strict.phylip.labels=strict.phylip.labels)
  writeLines(text, con=filename)
}

.as.phylip.dist=function(d, labels = NULL, strict.phylip.labels=TRUE) {
  if(class(d)=="list") {
    text = lapply(d, .as.phylip.dist, labels, strict.phylip.labels)
    return(do.call(c, text))
  }

  if(class(d)!="dist" & class(d)!="matrix") {
    warning("D must be distance object or matrix!")
    return(NULL);
  }
  dm=as.matrix(d);
  n=nrow(dm);

  if (is.null(labels)) {
    labels = rownames(dm);
    if (is.null(labels)) {
      labels = as.character(1:n);
    }
  }
  if (strict.phylip.labels) labels = sapply(labels, function(x){sprintf("%-10s",substr(x,1,10))});
  dupes = duplicated(labels)
  if (any(dupes)) {
    labels[which(dupes)] = sprintf("%-10s",paste(substr(labels[which(dupes)],1,8),1:length(which(dupes)),sep=""))
  }

  text=vector(mode="character");
  text[1]=n;

  for (i in 1:n) {
    text[i+1]=paste(labels[i],paste(dm[i,],collapse=" "),sep=" ");
  }

  return(text);
}

.lower.triangle = function(M, include.diagonal=FALSE) {
  ## extracts the lower triangular matrix of a matrix M as a vector (column-wise)
  if (!is.matrix(M)) return(NA)

  p=c()
  if (!include.diagonal) {
    for (i in 1:(ncol(M)-1)) {
      p=append(p, as.numeric(M[(i+1):nrow(M),i]))
    }
  } else {
    for (i in 1:ncol(M)) {
      p=append(p, as.numeric(M[i:nrow(M),i]))
    }
  }
  return(p)
}
