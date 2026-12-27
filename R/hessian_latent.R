# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 05/09/2026
#'
#' Hessian Matrix for Latent Models
#'
#' Compute the Hessian matrix of the objective function evaluated at the
#' parameter estimates of a fitted \code{"latent"} object.
#'
#' @description
#' The Hessian is computed with respect to the freely estimated parameters on
#' their optimization scale. Transformed parameters are therefore not included
#' as separate rows or columns.
#'
#' @param fit A fitted object inheriting from class \code{"latent"}.
#'
#' @return
#' A symmetric numeric matrix with one row and one column for each freely
#' estimated parameter. Row and column names correspond to
#' \code{fit@modelInfo$parameters_labels}.
#'
#' @details
#' The Hessian is evaluated at the parameter estimates stored in
#' \code{fit@Optim}. For models estimated by an alternative optimization
#' criterion, such as expectation-maximization, the estimator stored after
#' fitting determines the objective whose derivatives are evaluated.
#'
#' \code{\link{information.latent}} uses likelihood curvature to calculate
#' model-based covariance when that inference method applies.
#'
#' If the free coordinates are \eqn{\theta}{theta} and the fitted loss is
#' \eqn{F}, an entry is
#' \eqn{H_{ab}=\partial^2F/(\partial\theta_a\,\partial\theta_b)}{H[a,b] = d2F / (d theta[a] d theta[b])}.
#' A column gives the change in the gradient when one coordinate varies.
#' With a likelihood discrepancy, use \code{\link{information.latent}}
#' for curvature on the sampling-information scale.
#'
#' @examples
#' fit <- pois_reg(c(1, 2, 3, 2))
#' H <- hessian(fit)
#' u <- 0.1
#' get_dgrad <- utils::getFromNamespace("get_dgrad", "latent")
#' c(matrix_product = drop(H %*% u), directional = drop(get_dgrad(fit, u)$dg))
#'
#' @seealso
#' \code{\link{hessian}}, \code{\link{vcov.latent}},
#' \code{\link{jacobian.latent}}
#'
#' @param x Fitted model or collection of fitted models passed to the method.
#' @param ... Additional arguments to the generic.
#' @method hessian latent
#' @export
hessian.latent <- function(x, ..., fit = x) {

  # fit@modelInfo$control_optimizer$parameters[[1]] <- fit@Optim$parameters
  # fit@modelInfo$control_optimizer$transparameters[[1]] <- fit@Optim$transparameters

  # H <- get_hess(fit@modelInfo$control_manifold,
  #               fit@modelInfo$control_transform,
  #               fit@modelInfo$control_estimator,
  #               fit@modelInfo$control_optimizer)$h
  H <- get_hess(fit)$h

  rownames(H) <- colnames(H) <- fit@modelInfo$parameters_labels

  return(H)

}
