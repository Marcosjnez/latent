# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 17/08/2026

#### Auxiliary functions for fitting and post-estimation ####

fit_lyule <- function(dataList, modelInfo, control, se = TRUE) {

  #### Estimate the Yule association matrix ####

  yule_output <- yule_cor_full_rcpp(dataList$data,
                                    ipfp_maxit = control$ipfp_maxit,
                                    ipfp_tol = control$ipfp_tol,
                                    pinv_tol = control$pinv_tol,
                                    compute_se = se)

  S <- yule_output$cor
  rownames(S) <- colnames(S) <- dataList$item_names

  #### Identify the association-matrix parameter block ####

  S_name <- names(modelInfo$trans)[startsWith(names(modelInfo$trans), "S")]

  if(length(S_name) != 1L) {
    stop("Unable to identify the Yule association matrix")
  }

  S_labels <- c(modelInfo$trans[[S_name]])
  S_values <- c(S)

  #### Transformed parameters ####

  idx <- match(modelInfo$transparameters_labels, S_labels)

  if(anyNA(idx)) {
    stop("Unable to match the transformed Yule parameters")
  }

  transparameters <- S_values[idx]
  names(transparameters) <- modelInfo$transparameters_labels

  #### Free parameters ####

  idx <- match(modelInfo$parameters_labels,
               modelInfo$transparameters_labels)

  if(anyNA(idx)) {
    stop("Unable to match the free Yule parameters")
  }

  parameters <- transparameters[idx]
  names(parameters) <- modelInfo$parameters_labels

  #### Optimizer-style output ####

  Optim <- list(f = 0,
                elapsed = 0,
                parameters = parameters,
                transparameters = transparameters)

  #### Result ####

  result <- list(Optim = Optim,
                 yule_output = yule_output)

  return(result)

}

compute_se_lyule <- function(dataList, modelInfo, yule_output) {

  #### Off-diagonal standard errors ####

  lower_idx <- lower.tri(yule_output$cor, diag = FALSE)
  pair_se <- yule_output$se[lower_idx]

  if(length(pair_se) != length(modelInfo$parameters_labels)) {
    stop("The number of Yule standard errors does not match the number of free parameters")
  }

  #### Variance-covariance matrix ####

  # yule_cor_full_rcpp() already returns sampling standard errors, so no
  # additional multiplication or division by the sample size is required.
  VCOV <- diag(pair_se^2,
               nrow = length(pair_se),
               ncol = length(pair_se))

  rownames(VCOV) <- colnames(VCOV) <- modelInfo$parameters_labels

  se <- sqrt(diag(VCOV))
  names(se) <- modelInfo$parameters_labels

  #### Result ####

  result <- list(VCOV = VCOV,
                 se = se)

  return(result)

}
