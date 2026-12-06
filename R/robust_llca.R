# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026
#'
#' LatentGold-Style Robust Variance-Covariance Matrix
#'
#' Construct a sandwich covariance estimator for a fitted latent class model.
#'
#' @param fit A fitted object of class \code{"llca"}.
#'
#' @return A list containing the Hessian, empirical score covariance, robust
#'   variance-covariance matrix, standard errors, and method label.
#'
#' @param x Fitted model or collection of fitted models passed to the method.
#' @param ... Additional arguments to the generic.
#' @method robust llca
#' @export
robust.llca <- function(x, ..., fit = x) {

  conditional <- isTRUE(list(...)$.conditional)
  if(!conditional) {
    if(inherits(fit, "multistage")) return(.staged_information(fit, "robust"))
    cached <- .cached_information(fit, "robust")
    if(!is.null(cached)) return(cached)
  }
  if(!is.null(fit@dataList$lengths)) {
    stop("Robust standard errors based on trajectory scores are not implemented.")
  }

  if(fit@dataList$nobs <= 1L) {
    stop("Robust standard errors require more than one observation.")
  }

  #### Compute the Hessian ####

  # fit@modelInfo$control_optimizer$parameters[[1L]] <-
  #   fit@Optim$parameters
  # fit@modelInfo$control_optimizer$transparameters[[1L]] <-
  #   fit@Optim$transparameters

  labels <- fit@modelInfo$parameters_labels
  H <- hessian(fit)
  H <- validate_covariance_matrix(H, labels = labels,
                                  object_name = "LCA Hessian")
  Hinv <- invert_hessian_latent(
    fit = fit,
    H = H,
    labels = labels,
    object_name = "LCA Hessian"
  )

  #### Collect the gradient by response pattern ####

  pattern_weights <- fit@dataList$pattern_weights
  npatterns <- fit@dataList$npatterns
  nparam <- fit@modelInfo$nparam
  nobs <- fit@dataList$nobs
  nclasses <- fit@dataList$nclasses

  if(any(!is.finite(pattern_weights)) ||
     any(pattern_weights <= 0)) {
    stop("Response-pattern weights must be positive and finite.")
  }

  pattern_struct <- vector("list", length = npatterns)

  for(s in seq_len(npatterns)) {

    pattern_struct[[s]] <- list(
      estimator = "lca",
      parameters = list(fit@modelInfo$trans$class[s, ],
                        fit@modelInfo$trans$loglik[s, ]),
      extra = list(S = 1L,
                   I = nclasses,
                   weights = 1)
    )

  }

  pattern_estimators <- create_estimators(
    estimators = pattern_struct,
    structures = fit@modelInfo$trans
  )
  #### Empirical score covariance ####

  scores <- matrix(0, npatterns, nparam, dimnames = list(NULL, labels))
  for(s in seq_len(npatterns)) {
    # The penalty contributes to the Hessian, but is not a case score.
    fit@modelInfo$control_estimator <- pattern_estimators[s]
    scores[s, ] <- get_grad(fit)$g
  }
  B <- crossprod(scores * sqrt(pattern_weights))
  B <- B*nobs/(nobs-1L)
  B <- validate_covariance_matrix(B, labels = labels,
                                  object_name = "empirical score covariance")

  #### Sandwich estimator ####

  VCOV <- Hinv %*% B %*% Hinv
  VCOV <- validate_covariance_matrix(
    VCOV,
    labels = labels,
    object_name = "robust LCA variance-covariance matrix"
  )

  se <- standard_errors_from_vcov(
    VCOV,
    object_name = "robust LCA variance-covariance matrix"
  )

  #### Result ####

  result <- list(H = H,
                 B = B,
                 VCOV = VCOV,
                 se = se,
                 type = "robust")

  if(conditional) {
    result$objective_H <- H
    result$objective_inverse <- Hinv
  }

  return(result)

}
