# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

validate_lcfa_sample_covariance <- function(S, item_names) {

  if(is.data.frame(S)) {
    S <- as.matrix(S)
  }

  if(!is.matrix(S) || !is.numeric(S) || nrow(S) != ncol(S)) {
    stop("sample.cov must be a numeric square matrix or a list of numeric square matrices")
  }

  if(any(!is.finite(S))) {
    stop("sample.cov cannot contain missing or non-finite values")
  }

  rn <- rownames(S)
  cn <- colnames(S)

  if(is.null(rn) || is.null(cn) ||
     any(rn == "") || any(cn == "") ||
     anyDuplicated(rn) || anyDuplicated(cn)) {
    stop("sample.cov must have unique, non-empty rownames and colnames")
  }

  unknown_rows <- setdiff(rn, item_names)
  unknown_cols <- setdiff(cn, item_names)
  missing_rows <- setdiff(item_names, rn)
  missing_cols <- setdiff(item_names, cn)

  if(length(unknown_rows) > 0L || length(unknown_cols) > 0L ||
     length(missing_rows) > 0L || length(missing_cols) > 0L) {
    stop("rownames and colnames of sample.cov must match the observed variables in the model")
  }

  S <- S[item_names, item_names, drop = FALSE]

  if(!isSymmetric(S, tol = sqrt(.Machine$double.eps))) {
    stop("sample.cov must be symmetric")
  }

  #### Result ####

  return(S)

}

prepare_lcfa_sample_covariance <- function(S, sample.nobs,
                                           std.ov, likelihood) {

  if(std.ov) {

    if(any(diag(S) <= 0)) {
      stop("Observed variables cannot be standardized because at least one variance is non-positive")
    }

    item_names <- rownames(S)
    inv_sqrtdiagS <- diag(1/sqrt(diag(S)), nrow = nrow(S))
    S <- inv_sqrtdiagS %*% S %*% inv_sqrtdiagS
    rownames(S) <- colnames(S) <- item_names

  }

  if(likelihood == "normal") {
    S <- S*(sample.nobs-1L)/sample.nobs
  }

  #### Result ####

  return(S)

}

estimate_lcfa_sample_statistics <- function(data, model, cor,
                                            std.ov, se, compute_se = TRUE,
                                            likelihood, missing, control, ...) {

  #### Means ####

  control$propagate_uncertainty <- isTRUE(compute_se)

  fit_means <- lmean(data = data,
                     std.ov = std.ov,
                     se = compute_se,
                     control = control,
                     do.fit = TRUE)

  #### Covariances ####

  if(cor == "pearson") {

    fit_cov <- lpearson(data = data,
                        std.ov = std.ov,
                        VCOV = if(se == "robust") "robust" else "standard",
                        likelihood = likelihood,
                        missing = missing,
                        se = compute_se,
                        control = control,
                        do.fit = TRUE)

  } else if(cor == "poly") {

    fit_cov <- lpoly(data = data,
                     method = "two-step",
                     se = compute_se,
                     control = control,
                     do.fit = TRUE)

  } else if(cor == "yule") {

    fit_cov <- lyule(data = data,
                     se = compute_se,
                     control = control,
                     do.fit = TRUE)

  } else {

    stop("Unknown correlation type")

  }

  #### Sampling covariance methods ####

  fit_means@modelInfo$propagate_uncertainty <- isTRUE(compute_se)
  fit_cov@modelInfo$propagate_uncertainty <- isTRUE(compute_se)

  #### Result ####

  result <- list(fit_means = fit_means,
                 fit_cov = fit_cov)

  return(result)

}

lcfa_diagonal_weights <- function(NVCOV, labels, zero_allowed = FALSE,
                                  object_name = "sample statistic") {

  if(length(labels) == 0L) {

    #### Result ####

    return(numeric(0L))

  }

  if(is.null(rownames(NVCOV)) || is.null(colnames(NVCOV))) {
    stop("The N-scaled covariance matrix for ", object_name,
         " must have row and column names.")
  }

  idx <- match(labels, rownames(NVCOV))

  if(anyNA(idx)) {
    stop("At least one ", object_name,
         " label could not be matched to its N-scaled covariance matrix.")
  }

  variances <- diag(NVCOV)[idx]

  if(any(!is.finite(variances)) || any(variances < 0)) {
    stop("The N-scaled variances of ", object_name,
         " must be finite and non-negative.")
  }

  if(!zero_allowed && any(variances <= 0)) {
    stop("The N-scaled variances of ", object_name,
         " must be strictly positive.")
  }

  result <- numeric(length(variances))
  positive <- variances > 0
  result[positive] <- 1/variances[positive]

  #### Result ####

  return(result)

}
