# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026
#'
#' Variance-Covariance Matrix for Latent Objects
#'
#' @param fit A fitted object inheriting from class \code{"latent"}.
#' @param v Variance-covariance matrix of the freely estimated, untransformed
#'   parameters, in the original fitting coordinates. Omit \code{v} to obtain
#'   the fitted covariance matrix directly.
#' @param parameters Optional parameter specification identifying the parameters
#'   or transformed parameters to return. Without \code{v}, the default is
#'   the reported parameter set. With \code{v}, the default is the native
#'   order of the freely estimated parameters.
#'
#' @return The covariance matrix when \code{v} is omitted. With a supplied
#'   \code{v}, a list containing the selected covariance matrix and standard errors.
#'
#' @details
#' Transformation covariances are propagated incrementally in C++ using each
#' transformation's local derivatives. Use \code{jacobian.latent()} to request
#' the cumulative dependency Jacobian.
#'
#' For a local transformation \eqn{z=t(x)}, let \eqn{J} map changes in
#' \eqn{x} to changes in \eqn{z}. The new covariance is
#' \eqn{V_z=J V_x J^\top}{V_z = J V_x J'}. Its covariance with an earlier
#' quantity \eqn{a} is \eqn{J\,\mathrm{Cov}(x,a)}{J Cov(x,a)}. Carrying these
#' cross-covariances matters when derived quantities share inputs.
#'
#' @examples
#' y <- c(1, 2, 3, 2)
#' fit <- pois_reg(y, se = TRUE)
#' rate <- fit@modelInfo$trans$lambda[1, 1]
#' vcov(fit)  # Covariance on the stored coefficient scale
#' vcov(fit, v = vcov(fit), parameters = rate)$se
#' sqrt(mean(y) / length(y))  # Standard error on the mean-count scale
#'
#' @param object Fitted model or collection of fitted models passed to the method.
#' @param ... Additional arguments to the generic.
#' @method vcov latent
#' @export
vcov.latent <- function(object, v, parameters = NULL, ..., fit = object) {
  if(!missing(fit) && !missing(object)) return(.match_legacy_model("fit"))

  #### Check inputs ####

  if(!inherits(fit, "latent")) {
    stop("fit must inherit from class 'latent'.")
  }

  if(missing(v)) return(.reported_uncertainty(fit, parameters)$vcov)

  labels <- fit@modelInfo$parameters_labels

  v <- validate_covariance_matrix(
    v,
    labels = labels,
    object_name = "untransformed variance-covariance matrix"
  )

  if(is.null(parameters)) {

    parameters <- labels

  } else {

    selected_parameters <- unique(unlist(parameters))

    if(!all(selected_parameters %in%
            fit@modelInfo$transparameters_labels)) {
      stop("Unknown parameters.")
    }

  }

  selected_parameters <- unique(unlist(parameters, use.names = FALSE))
  if(all(selected_parameters %in% labels)) {
    V <- v[selected_parameters, selected_parameters, drop = FALSE]
    return(list(vcov = V, se = standard_errors_from_vcov(V)))
  }

  #### Fitted parameter values ####

  # fit@modelInfo$control_optimizer$parameters[[1L]] <-
  #   fit@Optim$parameters
  # fit@modelInfo$control_optimizer$transparameters[[1L]] <-
  #   fit@Optim$transparameters
  fit@modelInfo$control_optimizer$idx_transforms <-
    trans_depends(fit@modelInfo, parameters)

  #### Delta-method covariance ####

  # VCOV <- get_vcov(
  #   control_manifold = fit@modelInfo$control_manifold,
  #   control_transform = fit@modelInfo$control_transform,
  #   control_estimator = fit@modelInfo$control_estimator,
  #   control_optimizer = fit@modelInfo$control_optimizer,
  #   vcov = v
  # )
  VCOV <- get_vcov(fit, vcov = v)

  trans_labels <- fit@modelInfo$transparameters_labels
  rownames(VCOV$vcov) <- colnames(VCOV$vcov) <- trans_labels

  selected_parameters <- unique(unlist(parameters))
  selected_idx <- match(selected_parameters, trans_labels)

  if(anyNA(selected_idx)) {
    stop("The selected parameters could not be matched to the transformed ",
         "parameter coordinates.")
  }

  VCOV$vcov <- as.matrix(
    VCOV$vcov[selected_idx, selected_idx, drop = FALSE]
  )
  VCOV$vcov <- validate_covariance_matrix(
    VCOV$vcov,
    labels = selected_parameters,
    object_name = "transformed variance-covariance matrix"
  )

  VCOV$se <- standard_errors_from_vcov(
    VCOV$vcov,
    object_name = "transformed variance-covariance matrix"
  )

  #### Result ####

  return(VCOV)

}
