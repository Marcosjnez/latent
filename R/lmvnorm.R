# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 05/09/2026
#'
#' Saturated Multivariate-Normal Moments with Incomplete Data
#'
#' Estimate an unrestricted vector of means and variance-covariance matrix by
#' maximizing the multivariate-normal observed-data likelihood. Missing-data
#' patterns are represented internally by their means, covariance matrices, and
#' frequencies, but only one global mean vector and covariance matrix are
#' estimated per substantive group.
#'
#' @usage
#' lmvnorm(data, group = NULL, variables = NULL,
#'         se = TRUE, do.fit = TRUE, message = FALSE,
#'         control = NULL, ...)
#'
#' @param data A data frame or numeric matrix containing the observed variables.
#' @param group Optional character string identifying a grouping variable.
#' @param variables Optional character vector of observed-variable names, or a
#'   list containing one character vector per group. If \code{NULL}, all numeric
#'   columns other than the grouping variable are used.
#' @param se Logical or character. \code{TRUE}, \code{"standard"}, and
#'   \code{"information"} compute the information covariance matrix.
#'   \code{FALSE} skips its computation. Robust covariance estimation is not
#'   yet implemented for this estimator.
#' @param do.fit Logical. If \code{FALSE}, return the prepared but unfitted
#'   \code{"latent"} object.
#' @param message Logical. Print progress messages.
#' @param control Optional list of optimizer controls. Custom starting values
#'   may be supplied through \code{control$start}.
#' @param ... Additional arguments reserved for future extensions.
#'
#' @details
#' Within a group, an observation is modeled as multivariate normal with
#' mean vector \eqn{\mu} and covariance matrix \eqn{\Sigma}. A person
#' contributes only the marginal density of their observed variables.
#' Consider a missingness pattern with \eqn{p} observed variables and
#' \eqn{n} rows. Write \eqn{V} for the corresponding submatrix of
#' \eqn{\Sigma} and \eqn{d} for the difference between the pattern mean and
#' the corresponding subvector of \eqn{\mu}. If \eqn{S} is the covariance of
#' those rows with divisor \eqn{n}, their contribution to the loss is
#' \deqn{\frac{n}{2}\left[p\log(2\pi)+\log|V|+
#'        \mathrm{tr}(V^{-1}S)+d^\top V^{-1}d\right].}{
#'        n/2 * (p log(2 pi) + log det(V) + trace(inv(V) S) + t(d) inv(V) d).}
#' A singleton pattern has \eqn{S=0}. In a complete group this gives the
#' ordinary sample mean and the covariance matrix with divisor \eqn{n}.
#'
#' The objective sums these losses over patterns and groups. Each group has
#' its own moments. A row missing all its modeled variables is omitted.
#' Within each group, every variable needs at least two observations and
#' positive observed variance, and every pair must be observed together at
#' least once. Standard errors are based on the inverse Hessian of the summed
#' negative log likelihood, treating the observed pattern statistics as data.
#'
#' @return An S4 object of class \code{"latent"}. Its public parameter blocks
#'   are named \code{means} and \code{S} for a single group, with group suffixes
#'   for multiple groups. The joint finite-sample covariance of all estimated
#'   moments is stored in \code{fit@uncertainty$vcov}.
#'
#' @examples
#' X <- HolzingerSwineford1939[c("x1", "x2", "x3")]
#' X$x1[1:10] <- NA
#' fit <- lmvnorm(X)
#' fit@transformed_pars$means
#' fit@transformed_pars$S
#' fit@uncertainty$se
#' @seealso \code{\link{lmean}}, \code{\link{lpearson}}, \code{\link{lcfa}}
#'
#' @export
lmvnorm <- function(data, group = NULL, variables = NULL,
                    se = TRUE, do.fit = TRUE, message = FALSE,
                    control = NULL, ...) {

  #### Store original call ####

  mc <- match.call(expand.dots = TRUE)
  args <- .matched_arguments(match.call(expand.dots = FALSE), environment())

  #### Check input arguments ####

  if(!is.data.frame(data) && !is.matrix(data)) {
    stop("data must be a data.frame or matrix")
  }

  if(is.matrix(data)) {
    data <- as.data.frame(data)
  }

  if(nrow(data) < 1L || ncol(data) < 1L) {
    stop("data must contain at least one observation and one variable")
  }

  if(is.null(colnames(data)) ||
     any(colnames(data) == "") ||
     anyDuplicated(colnames(data))) {
    stop("data must have unique, non-empty column names")
  }

  if(!is.null(group) &&
     (!is.character(group) || length(group) != 1L || is.na(group))) {
    stop("group must be NULL or the name of one grouping variable")
  }

  if(!is.null(group) && !(group %in% colnames(data))) {
    stop("The grouping variable is not present in data")
  }

  if(!is.null(control) && !is.list(control)) {
    stop("control must be NULL or a list")
  }

  if(is.null(control)) {
    control <- list()
  }

  if(length(do.fit) != 1L || !is.logical(do.fit) || is.na(do.fit)) {
    stop("do.fit must be TRUE or FALSE")
  }

  if(length(message) != 1L || !is.logical(message) || is.na(message)) {
    stop("message must be TRUE or FALSE")
  }

  se_control <- normalize_lmvnorm_se(se)

  #### Check control parameters ####

  control <- lmvnorm_control(control)

  #### Create the dataList ####

  dataList <- create_lmvnorm_dataList(data = data,
                                      group = group,
                                      variables = variables,
                                      args = args)

  #### Create the model ####

  full_model <- create_lmvnorm_model(dataList = dataList,
                                     control = control)

  #### Create the manifold, transformation, and estimator structures ####

  modelInfo <- create_lmvnorm_modelInfo(dataList = dataList,
                                        full_model = full_model,
                                        control = control)

  #### Fit the model ####

  if(!do.fit) {

    result <- new("latent",
                  version          = as.character(packageVersion("latent")),
                  call             = mc,
                  timing           = numeric(),
                  dataList         = dataList,
                  modelInfo        = modelInfo,
                  Optim            = list(),
                  parameters       = list(),
                  transformed_pars = list(),
                  extra            = list())

    #### Result ####

    return(result)

  }

  if(message) {
    print_lmvnorm_message("Fitting saturated multivariate-normal moments")
  }

  Optim <- fit_lmvnorm(modelInfo = modelInfo)

  #### Process the outputs ####

  transformed_pars <- fill_in(modelInfo$trans,
                              Optim$transparameters)

  parameters <- transformed_pars[names(modelInfo$param)]

  #### latent object ####

  result <- new("latent",
                version          = as.character(packageVersion("latent")),
                call             = mc,
                timing           = Optim$elapsed,
                dataList         = dataList,
                modelInfo        = modelInfo,
                Optim            = Optim,
                parameters       = parameters,
                transformed_pars = transformed_pars,
                extra            = list())

  #### Standard errors ####

  if(se_control$compute) {
    if(message) print_lmvnorm_message("Computing standard errors")
    inference <- compute_se_lmvnorm(dataList = dataList,
                                    modelInfo = modelInfo,
                                    Optim = Optim)
    result <- .store_uncertainty(result, inference)
  }

  #### Result ####

  return(result)

}
