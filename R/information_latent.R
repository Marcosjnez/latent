# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 25/08/2026
#'
#' Information Variance-Covariance Matrix for Latent Models
#'
#' Compute the variance-covariance matrix of the freely estimated parameters of
#' a fitted latent-variable model.
#'
#' @param fit A fitted object inheriting from class \code{"latent"}.
#'
#' @return A list containing the Hessian, variance-covariance matrix, standard
#'   errors, and covariance-method metadata. Multistep and multistage fits also
#'   return the propagation matrices and joint covariance matrix.
#'
#' @details
#' Multistep and multistage models propagate the joint covariance from preceding
#' fits. Stochastic stages also include their conditional sampling covariance. Source
#' estimators such as \code{lmean()}, \code{lpearson()}, \code{lpoly()},
#' \code{lyule()}, and \code{lmvnorm()} use their analytic information
#' covariance. Remaining latent models use the inverse Hessian.
#'
#' If \code{fit@modelInfo$control_optimizer$se_method = "KKT"}, the
#' covariance of the freely estimated parameters is obtained from the parameter
#' block of the inverse bordered KKT matrix. The upper-left block is the Hessian
#' of the Lagrangian, including the second derivatives of active constraints.
#' When no active constraint is found, the ordinary Hessian inverse is used.
#'
#' For ordinary CFA maximum-likelihood models, the Hessian is evaluated with the
#' corresponding \code{cfa_ml} estimator because \code{cfa_fml} represents the
#' fitted discrepancy function rather than the information contribution used
#' for the covariance matrix. Conditional ML models use the observed Hessian
#' of the fixed-predictor log-likelihood, summed across missingness patterns.
#' Conditional ULS and DWLS propagate the full sampling covariance of the conditional
#' moments through the estimating equations, including covariances between
#' slopes, thresholds or intercepts, and residual association statistics.
#'
#' For a regular, unconstrained likelihood with summed negative log likelihood
#' \eqn{F}, the covariance is \eqn{\{\nabla^2 F(\hat\theta)\}^{-1}}{inverse Hessian of F at the estimate}.
#' With equality constraints the inverse can be computed on the feasible
#' tangent space or using the bordered KKT system, as set by \code{se_method}.
#' For example, an intercept-only Poisson model has log-mean information
#' \eqn{n\hat\lambda}{n * lambda_hat}, where \eqn{\hat\lambda}{lambda_hat}
#' is the sample mean count.
#'
#' @examples
#' y <- c(1, 2, 3, 2)
#' fit <- pois_reg(y)
#' information(fit)$VCOV
#' 1 / sum(y)  # Variance of the estimated log mean
#'
#' @aliases information
#' @param x Fitted model or collection of fitted models passed to the method.
#' @param ... Additional arguments to the generic.
#' @method information latent
#' @export
information.latent <- function(x, ..., fit = x) {

  #### Check inputs ####

  if(!inherits(fit, "latent")) {
    stop("fit must inherit from class 'latent'.")
  }

  if(length(fit@Optim$transparameters) == 0L) {
    stop("The latent object has not been fitted.")
  }

  labels <- fit@modelInfo$parameters_labels

  conditional <- isTRUE(list(...)$.conditional)
  if(!conditional) {
    if(inherits(fit, c("multistep", "multistage"))) return(.staged_information(fit))
    cached <- .cached_information(fit, "information")
    if(!is.null(cached)) return(cached)
  }
  if(length(fit@dataList$dwls_x) && length(labels)) {
    return(.lcfa_dwls_information(fit))
  }

  if(length(labels) == 0L) {

    empty <- matrix(numeric(0L), nrow = 0L, ncol = 0L,
                    dimnames = list(labels, labels))

    #### Result ####

    result <- list(H = empty,
                   VCOV = empty,
                   se = numeric(0L),
                   type = "information")

    return(result)

  }

  #### Analytic covariance of source estimators ####

  function_name <- fit@modelInfo$moment_estimator
  if(is.null(function_name)) function_name <- tail(as.character(fit@call[[1L]]), 1L)
  control <- fit@modelInfo$control_optimizer

  source_SE <- switch(
    function_name,
    lmean = compute_se_lmean(
      dataList = fit@dataList,
      modelInfo = fit@modelInfo,
      Optim = fit@Optim,
      control = control
    ),
    lpearson = {

      fit@dataList$VCOV_type <- "standard"

      compute_se_lpearson(
        dataList = fit@dataList,
        modelInfo = fit@modelInfo,
        Optim = fit@Optim,
        control = control
      )

    },
    lpoly = compute_se_lpoly(
      Optim = fit@Optim,
      dataList = fit@dataList,
      modelInfo = fit@modelInfo,
      parameters = fit@parameters
    ),
    lyule = {

      fit_output <- fit_lyule(
        dataList = fit@dataList,
        modelInfo = fit@modelInfo,
        control = control
      )

      compute_se_lyule(
        dataList = fit@dataList,
        modelInfo = fit@modelInfo,
        yule_output = fit_output$yule_output
      )

    },
    lmvnorm = compute_se_lmvnorm(
      dataList = fit@dataList,
      modelInfo = fit@modelInfo,
      Optim = fit@Optim
    ),
    NULL
  )

  if(!is.null(source_SE)) {

    VCOV <- validate_covariance_matrix(
      source_SE$VCOV,
      labels = labels,
      object_name = paste0(function_name,
                           " information variance-covariance matrix")
    )

    H <- tryCatch(source_SE$H,
                  error = function(e) NULL)

    if(!is.null(H)) {
      H <- validate_covariance_matrix(
        H,
        labels = labels,
        object_name = paste0(function_name, " Hessian")
      )
    }

    se <- standard_errors_from_vcov(
      VCOV,
      object_name = paste0(function_name,
                           " information variance-covariance matrix")
    )

    #### Result ####

    result <- list(H = H,
                   B = source_SE$B,
                   VCOV = VCOV,
                   se = se,
                   type = "information")

    return(result)

  }

  #### Information Hessian ####

  fit_information <- fit

  for(i in seq_along(fit_information@modelInfo$control_estimator)) {

    estimator <- fit_information@modelInfo$control_estimator[[i]]$estimator

    if(identical(estimator, "cfa_fml")) {
      fit_information@modelInfo$control_estimator[[i]]$estimator <- "cfa_ml"
    } else if(identical(estimator, "cfa_fml_x")) {
      # Use the conditional negative log-likelihood Hessian. The optimizer
      # weights the same discrepancy by n / total_nobs for each pattern.
      pattern_n <- fit_information@modelInfo$control_estimator[[i]]$n
      fit_information@modelInfo$control_estimator[[i]]$w <- pattern_n/2
    }

  }

  H <- hessian(fit_information)
  H <- validate_covariance_matrix(H,
                                  labels = labels,
                                  object_name = "Hessian")

  VCOV <- invert_hessian_latent(
    fit = fit_information,
    H = H,
    labels = labels,
    object_name = "Hessian"
  )

  se <- standard_errors_from_vcov(
    VCOV,
    object_name = "information variance-covariance matrix"
  )

  #### Result ####

  result <- list(H = H,
                 VCOV = VCOV,
                 se = se,
                 type = "information")

  if(conditional && identical(fit_information@modelInfo$control_estimator,
                              fit@modelInfo$control_estimator)) {
    result$objective_H <- H
    result$objective_inverse <- VCOV
  }

  return(result)

}

#### Reuse the native covariance only for the same inference method ####

.cached_information <- function(fit, type) {
  meta <- .fit_inference(fit)
  compatible <- identical(meta$requested_type, type) || identical(meta$type, type) ||
    (type == "information" && identical(meta$type, "standard")) ||
    (length(fit@dataList$dwls_x) > 0L && identical(meta$type, "sandwich"))
  if(!compatible) return(NULL)
  V <- .fit_native_vcov(fit)
  if(is.null(V)) return(NULL)
  stored <- .fit_uncertainty(fit)
  list(H = stored$H, B = stored$B, C = stored$C, VCOV = V,
       se = standard_errors_from_vcov(V),
       type = if(identical(meta$type, "standard")) "information" else meta$type)
}

#### Conditional least-squares sandwich covariance ####

.lcfa_dwls_information <- function(fit, include_intercepts = FALSE) {

  labels <- fit@modelInfo$parameters_labels
  trans <- fit@modelInfo$transparameters_labels
  n <- unlist(fit@dataList$nobs)
  N <- sum(n)
  yule <- identical(fit@dataList$cor, "yule")
  sample_size <- if(yule) N else N-length(n)
  J <- get_jacob(fit)$jacob[, match(labels, trans), drop = FALSE]
  H <- B <- matrix(0, length(labels), length(labels), dimnames = list(labels, labels))
  estimates <- fit@modelInfo$control_estimator
  controls <- Filter(function(e) !is.null(e$moment_index), estimates)
  stopifnot(length(controls) == length(n))

  if(include_intercepts) {
    intercepts <- fit@modelInfo$trans[fit@dataList$data_param$nu_group]
    names_mu <- unlist(intercepts, use.names = FALSE)
    cross <- matrix(0, length(labels), length(names_mu), dimnames = list(labels, names_mu))
    Vmu <- matrix(0, length(names_mu), length(names_mu), dimnames = list(names_mu, names_mu))
  }

  for(control in controls) {
    i <- control$group_index
    stats <- fit@dataList$dwls_x[[i]]
    index <- control$moment_index
    D <- as.matrix(J[control$indices[[1L]] + 1L, , drop = FALSE])
    WD <- stats$weights[index]*D
    fraction <- n[i]/N
    group_weight <- score_weight <- fraction
    if(yule) {
      # Each group's first-stage covariance is NACOV / n[i]. Its score in
      # the fitted objective is multiplied by control$w.
      group_weight <- control$w
      score_weight <- group_weight^2/fraction
    }
    H <- H + group_weight*crossprod(D, WD)
    B <- B + score_weight*crossprod(WD, stats$NACOV[index, index, drop = FALSE] %*% WD)

    if(include_intercepts) {
      # Profiled intercepts equal the unrestricted first-stage intercepts.
      # Their covariance with the fitted slopes is in the same joint NACOV.
      mu <- c(intercepts[[i]])
      j <- match(paste0(rownames(intercepts[[i]]), "~1"), names(stats$observed))
      cross[, mu] <- crossprod(WD, stats$NACOV[index, j, drop = FALSE])
      Vmu[mu, mu] <- stats$NACOV[j, j, drop = FALSE]/fraction
    }
  }

  # Include residual curvature for observed information and the Hessian of
  # any penalty in the derivative of the estimating equations.
  bread <- fit@dataList$LAV@Options$information.bread
  observed <- identical(bread, "observed") ||
    (identical(bread, "default") && .lcfa_has_thresholds(fit@dataList))
  if(observed || length(controls) < length(estimates)) {
    H <- hessian(fit)
  }
  Hinv <- invert_hessian_latent(fit, H, labels, object_name = "conditional least-squares information")
  V <- Hinv %*% B %*% Hinv / sample_size
  if(include_intercepts) {
    cross <- Hinv %*% cross / sample_size
    V <- rbind(cbind(V, cross), cbind(t(cross), Vmu/sample_size))
  }
  V <- (V+t(V))/2
  list(H = H, B = B/sample_size, VCOV = V, se = standard_errors_from_vcov(V),
       type = "sandwich")
}
