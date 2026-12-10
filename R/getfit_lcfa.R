# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 22/08/2026
#'
#' Fit Indices for CFA Models
#'
#' @param model A fitted object inheriting from class \code{"lcfa"}.
#' @param digits Number of decimal places used in the returned values.
#' @param fit_matrix Optional precomputed internal fit matrix. This argument is
#'   used by package post-processing methods to avoid refitting the direct-FIML
#'   saturated model more than once.
#'
#' @return A named numeric vector containing model dimensions and available fit
#'   statistics.
#' @details For likelihood fits, let \eqn{\ell} and \eqn{\ell_s} be the
#' fitted and saturated log likelihoods. The model statistic is
#' \eqn{2(\ell_s-\ell)}{2 * (logLik_saturated - logLik_model)}. The
#' information criteria are \eqn{-2\ell+2k}{-2 * logLik + 2 * k} and
#' \eqn{-2\ell+k\log N}{-2 * logLik + k * log(N)}, with parameter count
#' \eqn{k} and total sample size \eqn{N}. With least squares the reported
#' chi-square uses twice the sample size times the fitted discrepancy.
#' CFI compares excess discrepancy above the model degrees of freedom to
#' that of the independence model. RMSEA expresses excess discrepancy per
#' degree of freedom on a sample-size-adjusted scale. SRMR takes the square
#' root of the mean squared standardized covariance residual, using one
#' triangle including the diagonal.
#'
#' For conditional ML, AIC and BIC count the unrestricted response
#'   intercepts even when they are profiled out with \code{meanstructure = FALSE}.
#'   The reported \code{npar} counts the parameters estimated by the optimizer.
#'   SRMR summarizes residual covariance discrepancies, standardized by the
#'   saturated conditional response variances.
#'   Conditional ULS and DWLS report the unadjusted test statistic. The
#'   independence model estimates the response regressions and fixes the
#'   off-diagonal residual covariances to zero.
#'
#' @examples
#' fit <- lcfa(data = HolzingerSwineford1939,
#'             model = "visual =~ x1 + x2 + x3 + x4", se = FALSE)
#' getfit(fit)[c("chisq", "dof", "rmsea", "srmr")]
#'
#' @param x Fitted model or collection of fitted models passed to the method.
#' @param ... Additional arguments to the generic.
#' @method getfit lcfa
#' @export
getfit.lcfa <- function(x, digits = 3L, fit_matrix = NULL, ..., model = x) {
  if(!missing(model) && !missing(x)) return(.match_legacy_model("model"))

  #### Check inputs ####

  if(!inherits(model, "lcfa")) {
    stop("model must inherit from class 'lcfa'.")
  }

  if(!is.numeric(digits) ||
     length(digits) != 1L ||
     !is.finite(digits) ||
     digits < 0L ||
     digits != as.integer(digits)) {
    stop("digits must be a non-negative integer.")
  }

  nobs <- sum(unlist(model@dataList$nobs))
  nitems <- unlist(model@dataList$nitems)
  nfactors <- unlist(model@dataList$nfactors)
  nparam <- model@modelInfo$nparam
  dof <- model@modelInfo$dof
  dof_base <- sum(nitems*(nitems-1L)/2)

  if(is.null(fit_matrix)) {
    fit_matrix <- lcfa_fit_matrix(model)
  }

  likelihood_model <- model@dataList$estimator %in%
    c("ml", "fml")

  loglik <- NA_real_
  AIC <- NA_real_
  BIC <- NA_real_
  X2 <- NA_real_
  X2_base <- NA_real_

  if(likelihood_model) {

    loglik <- fit_matrix["loglik", "overall"]
    loglik_sat <- fit_matrix["loglik_sat", "overall"]
    loglik_base <- fit_matrix["loglik_base", "overall"]

    if(all(is.finite(c(loglik, loglik_sat)))) {
      X2 <- 2*(loglik_sat-loglik)
    }

    if(all(is.finite(c(loglik_base, loglik_sat)))) {
      X2_base <- 2*(loglik_sat-loglik_base)
    }

    if(is.finite(loglik)) {
      k <- nparam
      if(isTRUE(model@dataList$conditional_x) && !model@dataList$meanstructure) {
        k <- k+sum(nitems)
      }
      AIC <- -2*loglik+2*k
      BIC <- -2*loglik+log(nobs)*k
    }

  } else {

    loss <- fit_matrix["loss", "overall"]
    loss_base <- fit_matrix["loss_base", "overall"]

    if(is.finite(loss)) {
      X2 <- 2*nobs*loss
    }

    if(is.finite(loss_base)) {
      X2_base <- 2*nobs*loss_base
    }

  }

  pvalue <- if(is.finite(X2) && dof > 0L) {
    stats::pchisq(X2, df = dof, lower.tail = FALSE)
  } else {
    NA_real_
  }

  CFI <- NA_real_

  if(all(is.finite(c(X2, X2_base)))) {

    numerator <- max(X2-dof, 0)
    denominator <- max(X2-dof,
                       X2_base-dof_base,
                       0)

    CFI <- if(denominator > 0) {
      1-numerator/denominator
    } else {
      1
    }

    CFI <- min(max(CFI, 0), 1)

  }

  RMSEA <- if(is.finite(X2) &&
              dof > 0L &&
              nobs > 1L) {
    # Conditional least squares uses n_g - 1 observations per group in the test statistic.
    sample_size <- if(length(model@dataList$dwls_x)) {
      (nobs-model@dataList$ngroups)/model@dataList$ngroups
    } else {
      nobs-1L
    }
    sqrt(max((X2-dof)/(dof*sample_size), 0))
  } else {
    NA_real_
  }

  #### Standardized residual mean square ####

  residuals <- tryCatch(
    lcfa_residuals(model),
    error = function(e) NULL
  )
  standardized_residuals <- numeric(0L)

  if(!is.null(residuals)) {

    for(i in seq_along(residuals)) {

      covariance <- residuals[[i]]$covariance
      sample_covariance <- model@dataList$sample.cov[[i]]
      if(isTRUE(model@dataList$conditional_x)) {
        model_name <- model@dataList$data_param$model_group[i]
        sample_covariance <- covariance+model@transformed_pars[[model_name]]
      }
      variances <- diag(sample_covariance)

      if(all(is.finite(variances)) &&
         all(variances > 0)) {

        scale <- outer(sqrt(variances),
                       sqrt(variances))
        residual_correlation <- covariance/scale

        standardized_residuals <- c(
          standardized_residuals,
          residual_correlation[
            lower.tri(residual_correlation, diag = TRUE)
          ]
        )

      }

    }

  }

  SRMR <- if(length(standardized_residuals) > 0L &&
             all(is.finite(standardized_residuals))) {
    sqrt(mean(standardized_residuals^2))
  } else {
    NA_real_
  }

  result <- c(
    ngroups = model@dataList$ngroups,
    nfactors = sum(nfactors),
    npar = nparam,
    nobs = nobs,
    loglik = loglik,
    AIC = AIC,
    BIC = BIC,
    chisq = X2,
    dof = dof,
    pvalue = pvalue,
    cfi = CFI,
    rmsea = RMSEA,
    srmr = SRMR
  )

  result <- round(result, digits = digits)
  class(result) <- c("getfit.lcfa", "numeric")

  #### Result ####

  return(result)

}
