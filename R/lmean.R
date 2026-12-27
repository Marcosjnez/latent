# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 21/08/2026
#'
#' Sample Means
#'
#' Estimate the sample means of a set of observed variables and their
#' asymptotic covariance matrix.
#'
#' @usage
#' lmean(data, model = NULL, std.ov = FALSE, se = TRUE,
#'       do.fit = TRUE, message = FALSE,
#'       control = NULL, ...)
#'
#' @param data A data frame or matrix containing numeric observed variables.
#'   Column names are required and are used as the observed-variable labels.
#' @param model Optional model specification reserved for internal model setup.
#' @param std.ov Logical. If \code{TRUE}, the observed variables are treated as
#'   standardized and all mean parameters are fixed to zero. Their asymptotic
#'   covariance matrix and standard errors are consequently also zero.
#' @param se Logical. Compute and store the sampling covariance matrix. When
#'   \code{FALSE}, \code{uncertainty} remains empty and the object is marked as a
#'   fixed computational statistic rather than an uncertainty source.
#' @param do.fit Logical. If \code{TRUE}, compute the sample means. If
#'   \code{FALSE}, return the prepared but unfitted \code{"latent"} object.
#' @param message Logical. Print progress messages during estimation.
#' @param control Optional list of internal control parameters. Custom starting
#'   values can be supplied through \code{control$start}.
#' @param ... Additional arguments reserved for future extensions.
#'
#' @details
#' One row represents one independent observation. For variable \eqn{j}, let
#' \eqn{O_j} be the rows with observed values and \eqn{n_j} their number.
#' The estimate is \eqn{\bar{x}_j = \sum_{i\in O_j} x_{ij}/n_j}{mean(x_j)}.
#' With complete data the sampling covariance of the vector of means is
#' \eqn{S/n}, where \eqn{S} is the covariance matrix with divisor \eqn{n-1}.
#'
#' With missing data, let \eqn{n_{jk}} be the number of rows observed on both
#' variables. Compute \eqn{s_{jk}} by summing
#' \eqn{(x_{ij}-\bar{x}_j)(x_{ik}-\bar{x}_k)} over those rows and dividing by
#' \eqn{n_{jk}-1}. The covariance of the two estimated means is
#' \eqn{n_{jk}s_{jk}/(n_j n_k)}. Centering uses each variable's own available
#' mean. An entry with fewer than two shared observations is set to zero.
#' Standard errors are the square roots of the diagonal.
#'
#' When \code{std.ov = TRUE}, the mean parameters are fixed to zero rather than
#' estimated. This is the appropriate mean structure for standardized observed
#' variables. Because these values are fixed, their variance-covariance matrix
#' and standard errors are set to zero.
#'
#' The estimates and their joint covariance can serve as inputs to a later
#' estimation step.
#'
#' @return An S4 object of class \code{"latent"}. The object contains the
#'   processed data in \code{dataList}, the parameter and model structures in
#'   \code{modelInfo}, the estimated means in \code{Optim}, sampling uncertainty
#'   in \code{uncertainty}, and the parameter-shaped results in \code{parameters} and
#'   \code{transformed_pars}.
#'
#' @examples
#' X <- HolzingerSwineford1939[c("x1", "x2", "x3")]
#' fit <- lmean(X)
#' fit@transformed_pars$means
#' vcov(fit)
#' all.equal(unname(vcov(fit)), unname(cov(X) / nrow(X)))
#' @seealso \code{\link{lpearson}}, \code{\link{lmvnorm}}
#'
#' @export
lmean <- function(data,
                  model = NULL,
                  std.ov = FALSE,
                  se = TRUE,
                  do.fit = TRUE,
                  message = FALSE,
                  control = NULL,
                  ...) {

  #### Check input arguments ####

  if(!is.data.frame(data) && !is.matrix(data)) {
    stop("data must be a data.frame or matrix")
  }

  if(nrow(data) < 1L || ncol(data) < 1L) {
    stop("data must contain at least one observation and one variable")
  }

  if(is.data.frame(data)) {
    numeric_columns <- vapply(data, is.numeric, logical(1L))
    if(!all(numeric_columns)) {
      stop("All variables in data must be numeric")
    }
  } else if(!is.numeric(data)) {
    stop("data must be numeric")
  }

  if(is.null(colnames(data)) ||
     any(colnames(data) == "") ||
     anyDuplicated(colnames(data))) {
    stop("data must have unique, non-empty column names")
  }

  if(length(std.ov) != 1L || !is.logical(std.ov) || is.na(std.ov)) {
    stop("std.ov must be TRUE or FALSE")
  }

  if(length(se) != 1L || !is.logical(se) || is.na(se)) {
    stop("se must be TRUE or FALSE")
  }

  if(length(do.fit) != 1L || !is.logical(do.fit) || is.na(do.fit)) {
    stop("do.fit must be TRUE or FALSE")
  }

  if(length(message) != 1L || !is.logical(message) || is.na(message)) {
    stop("message must be TRUE or FALSE")
  }

  #### Store original call ####

  mc <- match.call()

  #### Check control parameters ####

  control$std.ov <- std.ov
  control$se <- se
  control$propagate_uncertainty <- isTRUE(se)
  control <- lmean_control(control)

  #### Create the dataList ####

  dataList <- create_lmean_dataList(data = data,
                                    control = control)

  #### Create the model ####

  full_model <- create_lmean_model(dataList = dataList,
                                   model = model,
                                   control = control)

  #### Create the manifold, transformation, and estimator structures ####

  modelInfo <- create_lmean_modelInfo(dataList = dataList,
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
    print_lmean_message("Fitting the model")
  }

  Optim <- fit_lmean(dataList = dataList,
                     modelInfo = modelInfo,
                     control = control)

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

  if(se) {
    inference <- compute_se_lmean(dataList = dataList,
                                  modelInfo = modelInfo,
                                  Optim = Optim,
                                  control = control)
    inference$type <- "standard"
    result <- .store_uncertainty(result, inference)
  }

  #### Result ####

  return(result)

}
