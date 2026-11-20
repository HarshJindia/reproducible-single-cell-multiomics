score <- function(z,genes) {
  sub <- z[genes,,drop=FALSE]
  if(!nrow(sub))return(rep(NA_real_,ncol(z)))
  colMeans(sub,na.rm=TRUE)
}
