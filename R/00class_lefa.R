# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 23/08/2026
#'
#' Exploratory Factor Analysis Class
#'
#' The \code{"lefa"} class stores a rotated exploratory factor analysis and
#' inherits the deterministic multistep covariance machinery. The unrotated
#' \code{lcfa} model is retained in the \code{extra} slot.
#' The rotated loading matrix and factor covariance reproduce the common
#' covariance from that model. Use \code{latInspect(fit, "lambda")} for
#' rotated loadings and \code{latInspect(fit, "efa")} for the fitted
#' extraction object. \code{\link{lefa}} illustrates both stages and
#' \code{\link{se.lefa}} describes uncertainty in the rotated parameters.
#'
#' @name lefa-class
#' @rdname lefa-class
#' @examples
#' set.seed(1)
#' fit <- lefa(data = HolzingerSwineford1939[paste0("x", 1:6)],
#'             nfactors = 2L, se = FALSE)
#' methods::is(fit, "lefa")
#' methods::is(latInspect(fit, "efa"), "lcfa")
setClass("lefa",
         contains = "multistep")
