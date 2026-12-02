zrows <- function(x) {
  mu <- rowMeans(x,na.rm=TRUE)
  sdv <- apply(x,1L,sd,na.rm=TRUE)
  zz <- sweep(x,1L,mu,'-')
  good <- is.finite(sdv)&sdv>0
  zz[good,] <- sweep(zz[good,,drop=FALSE],1L,sdv[good],'/')
  zz[!good,] <- NA_real_
  zz
}
