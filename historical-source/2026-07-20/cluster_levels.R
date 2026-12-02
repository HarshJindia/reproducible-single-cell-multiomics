sort_cluster_levels <- function(x) {

  lv <- unique(as.character(x))
  lv <- lv[!is.na(lv)]

  if (
    length(lv) > 0 &&
    all(grepl("^[0-9]+$", lv))
  ) {
    lv <- lv[order(as.numeric(lv))]
  } else {
    lv <- sort(lv)
  }

  lv
}
