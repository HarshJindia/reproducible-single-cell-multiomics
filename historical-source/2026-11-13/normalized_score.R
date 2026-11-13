normscore <- function(count,depth) {
  log1p(10000*sum(count)/sum(depth))
}
