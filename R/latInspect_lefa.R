# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026
#'
#' Inspect Fitted Exploratory Factor Analysis Objects
#'
#' @param fit A fitted object inheriting from class \code{"lefa"}.
#' @param what Character string identifying the requested component. Use
#'   \code{"lambda"} for rotated loadings, \code{"psi"} for the rotated
#'   factor covariance, \code{"rotation.matrix"} for the change of axes,
#'   and \code{"rotation.loss"} for the minimized rotation criterion.
#'   \code{"unrotated.lambda"} gives the extraction loadings and \code{"efa"}
#'   retrieves the fitted extraction model.
#' @param sort Logical. Sort/orient only the requested output; defaults to TRUE.
#'
#' @return The selected rotated parameters, the extraction fit, or a component
#'   inspected in the extraction fit.
#' @details A loading is a regression coefficient relating an indicator to
#' a factor in the measurement equation. With correlated factors, an
#' indicator can also correlate with another factor through their covariance.
#' For standardized factors the corresponding indicator--factor covariance
#' matrix is \eqn{\Lambda\Phi}{Lambda Phi}, where \eqn{\Lambda} and
#' \eqn{\Phi} are the rotated loadings and factor covariance. Use the same
#' display ordering and signs when combining blocks.
#'
#' @examples
#' set.seed(1)
#' fit <- lefa(data = HolzingerSwineford1939[paste0("x", 1:6)],
#'             nfactors = 2L, se = FALSE)
#' L <- latInspect(fit, "lambda", sort = FALSE)[[1]]
#' Phi <- latInspect(fit, "psi", sort = FALSE)[[1]]
#' round(L %*% Phi, 2)
#'
#' @param x Fitted model or collection of fitted models passed to the method.
#' @param ... Additional arguments to the generic.
#' @method latInspect lefa
#' @export
latInspect.lefa <- function(x, what = "est", sort = TRUE, ..., fit = x) {
  if(!missing(fit) && !missing(x)) return(.match_legacy_model("fit"))

  if(!inherits(fit, "lefa")) {
    stop("fit must inherit from class 'lefa'.")
  }

  result <- latInspect.latent(fit, what = what, sort = sort, ...)

  #### Result ####

  return(result)

}
