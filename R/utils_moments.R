# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 05/09/2026

create_lmvnorm_patterns <- function(data) {

  missing_matrix <- is.na(data)
  if(any(missing_matrix)) {
    key <- do.call(paste0, unname(lapply(as.data.frame(missing_matrix), as.integer)))
    group <- match(key, unique(key))
    rows_by_pattern <- split(seq_along(group), group)
    rows_by_pattern <- rows_by_pattern[order(-lengths(rows_by_pattern))]
  } else {
    rows_by_pattern <- list(seq_len(nrow(data)))
  }

  result <- vector("list", length(rows_by_pattern))

  for(i in seq_along(rows_by_pattern)) {

    rows <- rows_by_pattern[[i]]
    observed <- !missing_matrix[rows[1L], ]
    observed_names <- colnames(data)[observed]
    X <- as.matrix(data[rows, observed, drop = FALSE])
    n <- nrow(X)
    means <- colMeans(X)

    if(n > 1L) {
      centered <- sweep(X, MARGIN = 2L, STATS = means, FUN = "-")
      S <- crossprod(centered)/n
    } else {
      S <- matrix(0, nrow = ncol(X), ncol = ncol(X))
    }

    rownames(S) <- colnames(S) <- observed_names
    names(means) <- observed_names

    result[[i]] <- list(observed = observed,
                        observed_names = observed_names,
                        nobs = n,
                        means = means,
                        covariance = S)

  }

  #### Result ####

  return(result)

}

initial_lmvnorm_covariance <- function(data) {

  S <- suppressWarnings(stats::cov(data,
                                   use = "pairwise.complete.obs"))
  S <- as.matrix(S)
  dimnames(S) <- list(colnames(data), colnames(data))

  S[!is.finite(S)] <- 0
  S <- (S+t(S))/2

  diag(S) <- ifelse(diag(S) > 0, diag(S), 1)

  result <- make_positive_definite_lmvnorm(S)

  #### Result ####

  return(result)

}

make_positive_definite_lmvnorm <- function(S, eps = 1e-05) {

  S <- (S+t(S))/2
  eig <- eigen(S, symmetric = TRUE)
  eig$values <- pmax(eig$values, eps)

  result <- eig$vectors %*%
    diag(eig$values, nrow = length(eig$values)) %*%
    t(eig$vectors)
  result <- (result+t(result))/2
  dimnames(result) <- dimnames(S)

  #### Result ####

  return(result)

}
