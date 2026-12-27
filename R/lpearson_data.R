# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 21/08/2026

#### Function to create the dataList ####

create_lpearson_dataList <- function(data, control) {

  #### Sample covariance or correlation matrix ####

  if(control$missing %in% c("complete.obs", "na.or.complete")) {
    data <- data[complete.cases(data), , drop = FALSE]
    if(nrow(data) == 0L) stop("No complete observations remain")
  }
  sample_stats <- sample_lpearson(data = data,
                                  control = control)

  #### Result ####

  result <- list(data = data,
                 nobs = nrow(data),
                 nitems = ncol(data),
                 npatterns = nrow(data),
                 item_names = colnames(data),
                 S = sample_stats$S,
                 VCOV_type = sample_stats$VCOV_type,
                 likelihood = sample_stats$likelihood)

  return(result)

}

#### Auxiliary functions for create_lpearson_dataList ####

sample_lpearson <- function(data, control) {

  nobs <- nrow(data)

  if(nobs < 2L) {

    S <- t(as.matrix(data)) %*% as.matrix(data)
    VCOV_type <- "standard"
    likelihood <- "wishart"

  } else {

    S <- stats::cov(data, use = control$missing)
    VCOV_type <- control$VCOV
    likelihood <- control$likelihood

  }

  rownames(S) <- colnames(S) <- colnames(data)

  variances <- diag(S)
  # Each covariance uses its own number of available pairs.
  pairwise_normal <- likelihood == "normal" &&
    control$missing == "pairwise.complete.obs" && anyNA(data)
  if(pairwise_normal) {
    n_pair <- crossprod(!is.na(as.matrix(data)))
    if(any(n_pair < 2L)) stop("Each covariance needs at least two joint observations")
    S <- S*((n_pair-1L)/n_pair)
  }

  if(control$std.ov) {

    if(any(!is.finite(variances)) || any(variances <= 0)) {
      stop("Observed variables cannot be standardized because at least one variance is non-positive or non-finite")
    }

    S <- S/sqrt(outer(variances, variances))

  }

  # Preserve the existing lpearson convention: under the normal likelihood the
  # sample matrix uses N rather than N-1 in the denominator.
  if(likelihood == "normal" && !pairwise_normal) {
    S <- S*(nobs-1L)/nobs
  }

  #### Result ####

  result <- list(S = S,
                 VCOV_type = VCOV_type,
                 likelihood = likelihood)

  return(result)

}
