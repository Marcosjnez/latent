# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026
#'
#' Robust Variance-Covariance Matrix for Latent Models
#'
#' Compute or retrieve the robust variance-covariance matrix of the freely
#' estimated parameters of a fitted latent-variable model.
#'
#' @param fit A fitted object inheriting from class \code{"latent"}.
#'
#' @return A list containing the Hessian when available, the empirical score
#'   covariance when available, the variance-covariance matrix, standard errors,
#'   and covariance-method metadata.
#'
#' @details
#' Deterministic multistep models use the same propagated covariance for
#' \code{information()} and \code{robust()} because the covariance method of
#' every preceding statistic is fixed when the multistep model is fitted.
#'
#' Pearson covariance and correlation estimators compute their robust covariance
#' directly from the observed data. Other latent models reuse a stored robust
#' covariance when one is available. If no robust covariance has been defined,
#' the information covariance is returned with a warning.
#'
#' Direct robust likelihood scores are not yet available for ordinary
#' \code{"lcfa"} likelihood models.
#' For conditional ULS and DWLS, \code{robust()} and \code{information()} both use
#' the joint sampling covariance of the moments supplied to the estimator.
#'
#' In a score-based sandwich calculation, \eqn{P} is the inverse derivative
#' of the estimating gradient, and \eqn{B} estimates its sampling covariance
#' on the same scale. Then \eqn{V=PBP^\top}{V = P B P'}. For sample
#' correlations the Pearson method obtains the covariance directly from the
#' joint variation of the observed moments.
#'
#' @examples
#' fit <- lpearson(data = iris[1:3], VCOV = "robust")
#' robust(fit)$se
#'
#' @aliases robust
#' @param x Fitted model or collection of fitted models passed to the method.
#' @param ... Additional arguments to the generic.
#' @method robust latent
#' @export
robust.latent <- function(x, ..., fit = x) {

  #### Check inputs ####

  if(!inherits(fit, "latent")) {
    stop("fit must inherit from class 'latent'.")
  }

  if(length(fit@Optim$transparameters) == 0L) {
    stop("The latent object has not been fitted.")
  }

  conditional <- isTRUE(list(...)$.conditional)
  if(!conditional) {
    if(inherits(fit, c("multistep", "multistage"))) return(.staged_information(fit, "robust"))
    cached <- .cached_information(fit, "robust")
    if(!is.null(cached)) return(cached)
  }

  #### Direct CFA likelihood ####

  if(inherits(fit, "lcfa")) {
    if(length(fit@dataList$dwls_x)) return(information.latent(fit, .conditional = conditional))
    stop("Robust standard errors are not yet implemented for ordinary lcfa ",
         "likelihood models. Use information standard errors, or a multistep ",
         "analysis whose parent statistic supplies a robust VCOV matrix.")
  }

  labels <- fit@modelInfo$parameters_labels
  function_name <- fit@modelInfo$moment_estimator
  if(is.null(function_name)) function_name <- tail(as.character(fit@call[[1L]]), 1L)

  #### Pearson robust covariance ####

  if(function_name == "lpearson") {

    control <- fit@modelInfo$control_optimizer
    fit@dataList$VCOV_type <- "robust"

    robust_SE <- compute_se_lpearson(
      dataList = fit@dataList,
      modelInfo = fit@modelInfo,
      Optim = fit@Optim,
      control = control
    )

    VCOV <- validate_covariance_matrix(
      robust_SE$VCOV,
      labels = labels,
      object_name = "Pearson robust variance-covariance matrix"
    )

    se <- standard_errors_from_vcov(
      VCOV,
      object_name = "Pearson robust variance-covariance matrix"
    )

    #### Result ####

    result <- list(H = NULL,
                   B = NULL,
                   VCOV = VCOV,
                   se = se,
                   type = "robust")

    return(result)

  }

  warning("No robust covariance has been defined for ",
          paste(class(fit), collapse = "/"),
          "; the information covariance matrix was returned.")

  result <- information.latent(fit, .conditional = conditional)
  result$type <- "information_fallback"

  #### Result ####

  return(result)

}
