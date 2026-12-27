# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 06/09/2026

#### Function to create the dataList ####

create_lpoly_dataList <- function(data, control) {

  #### Polychoric sample statistics ####

  polychorics <- polyfast(as.matrix(data), cores = control$cores)

  S <- polychorics$correlation
  taus <- polychorics$thresholds
  n <- polychorics$contingency_tables

  item_label <- colnames(data)
  rownames(S) <- colnames(S) <- item_label
  names(taus) <- item_label

  nobs <- nrow(data)
  nitems <- ncol(data)
  npatterns <- length(unlist(n))

  K <- vapply(taus, FUN = function(x) {
    length(x)-2L
  }, FUN.VALUE = integer(1L))

  item_cat <- setNames(polychorics$category_levels, item_label)

  #### Result ####

  result <- list(data = data,
                 nobs = nobs,
                 nitems = nitems,
                 npatterns = npatterns,
                 item_label = item_label,
                 n = n,
                 polychorics = polychorics,
                 S = S,
                 taus = taus,
                 K = K,
                 item_cat = item_cat)

  return(result)

}
