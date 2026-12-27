# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 06/09/2026
#'
#' Polychoric Correlation Matrix
#'
#' Estimate a polychoric correlation matrix from ordinal data using one-step or
#' two-step estimation.
#'
#' @usage
#' lpoly(data, method = "two-step", model = NULL,
#'       positive = FALSE, penalties = FALSE,
#'       start = NULL, se = TRUE, do.fit = TRUE, message = FALSE,
#'       control = NULL, ...)
#'
#' @param data A data frame or matrix containing ordinal variables coded
#'   numerically.
#' @param method Character string indicating the estimation method. Available
#'   options are \code{"one-step"} and \code{"two-step"}.
#' @param model Optional named list used with \code{method = "one-step"} to
#'   fix parameters or impose equality constraints. Names should correspond to
#'   parameter blocks such as \code{S} or the threshold blocks. Numeric values
#'   fix parameters, repeated character labels impose equality constraints, and
#'   \code{NA} leaves the corresponding parameter unchanged.
#' @param positive Logical. If \code{TRUE}, the correlation matrix is
#'   represented as \eqn{X^\top X}, with a unit-length column of \eqn{X}
#'   for each item. This gives a positive semidefinite matrix with unit
#'   diagonal. This option is available for one-step estimation.
#' @param penalties Logical value or named list controlling regularization. If
#'   \code{TRUE}, the default penalty adds \eqn{-w\log|R|} for the correlation
#'   matrix \eqn{R}, with \eqn{w=0.001}. A named list such as
#'   \code{list(logdet = list(w = 0.01))} changes the weight. Two-step
#'   estimation does not use penalties.
#' @param start Optional named list of starting values used with
#'   \code{method = "one-step"}. Names should correspond to parameter blocks in
#'   the model. Partial matrices/vectors and \code{NA} values are handled in the
#'   same way as in \code{lca()}.
#' @param se Logical. Compute the sampling covariance and standard errors
#'   for the selected method. One-step estimation uses the composite-likelihood
#'   sandwich covariance.
#' @param do.fit Logical. If \code{FALSE}, return the prepared but unfitted
#'   \code{"latent"} object.
#' @param message Logical. Print progress messages during estimation.
#' @param control Optional list of optimization controls. \code{cores} is a
#'   positive integer (default 1) controlling OpenMP threads for \code{polyfast()}
#'   when obtaining the initial/two-step polychoric estimates. The two-step
#'   ACOV itself is not OpenMP-parallelized.
#' @param ... Additional arguments reserved for future extensions.
#'
#' @details
#' An observed ordered item records which interval contains an unobserved
#' standard normal response. Item \eqn{j} takes category \eqn{a} when
#' \eqn{\tau_{j,a-1}<Z_j\le\tau_{j,a}}. The outer thresholds are minus and
#' plus infinity. For two items, \eqn{(Z_j,Z_k)} has a bivariate standard
#' normal distribution with correlation \eqn{\rho_{jk}}. The probability of
#' a cell is its probability over the rectangle defined by the two intervals.
#' The polychoric correlation is on this underlying normal scale.
#'
#' With \code{method = "two-step"}, each threshold is the standard normal
#' quantile of the observed marginal cumulative proportion. The thresholds
#' are held fixed while each pair's cell counts are fitted by maximum
#' likelihood. Items use their available responses for the thresholds and
#' jointly observed responses for the pair tables. The calculation of
#' sampling uncertainty includes estimation of the thresholds.
#'
#' With \code{method = "one-step"}, thresholds and correlations are varied
#' together. The criterion sums \eqn{-n_{ab}\log(p_{ab})} over cells and
#' item pairs and divides by the number of input rows, where \eqn{n_{ab}} is
#' the observed cell count and \eqn{p_{ab}} the fitted rectangle probability.
#' Each person's score sums their observed-pair contributions. Its variation
#' across people supplies the middle matrix of the sandwich covariance.
#'
#' The two-step method always uses the unconstrained pairwise estimator and
#' therefore does not support \code{model}, \code{start}, \code{positive}, or
#' \code{penalties}. Model constraints and custom starts are available for
#' \code{method = "one-step"}.
#'
#' @return An S4 object of class \code{"latent"}. The object contains the
#'   processed data in \code{dataList}, the model and optimization structures in
#'   \code{modelInfo}, optimizer output in \code{Optim}, and the estimated
#'   parameter structures in \code{parameters} and \code{transformed_pars}.
#'
#' @examples
#' items <- values[c("A", "B", "C")]
#' fit <- lpoly(items)
#' fit@transformed_pars$S
#' fit@uncertainty$se
#'
#' joint <- lpoly(items, method = "one-step", se = FALSE)
#' joint@transformed_pars$S
#' @seealso \code{\link{lyule}}, \code{\link{lcfa}}
#'
#' @export
lpoly <- function(data,
                  method = "two-step",
                  model = NULL,
                  positive = FALSE,
                  penalties = FALSE,
                  start = NULL,
                  se = TRUE,
                  do.fit = TRUE,
                  message = FALSE,
                  control = NULL,
                  ...) {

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

  if(nrow(data) < 2L || ncol(data) == 0L) {
    stop("Ordinal data must contain at least two observations and one variable")
  }

  if(is.null(colnames(data)) ||
     any(colnames(data) == "") ||
     anyDuplicated(colnames(data))) {
    stop("data must have unique, non-empty column names")
  }

  numeric_data <- vapply(data, is.numeric, logical(1L))
  if(!all(numeric_data)) {
    stop("All variables in data must be numeric ordinal variables")
  }

  method <- match.arg(tolower(method), c("one-step", "two-step"))
  if(method == "one-step" && ncol(data) < 2L) {
    stop("The pairwise one-step likelihood requires at least two variables")
  }

  if(!is.logical(positive) || length(positive) != 1L || is.na(positive)) {
    stop("positive must be TRUE or FALSE")
  }

  if(!is.logical(se) || length(se) != 1L || is.na(se)) {
    stop("se must be TRUE or FALSE")
  }

  if(!is.logical(do.fit) || length(do.fit) != 1L || is.na(do.fit)) {
    stop("do.fit must be TRUE or FALSE")
  }

  if(!is.logical(message) || length(message) != 1L || is.na(message)) {
    stop("message must be TRUE or FALSE")
  }

  if(!is.null(model)) {

    if(!is.list(model)) {
      stop("model must be NULL or a named list")
    }

    if(is.null(names(model)) ||
       any(names(model) == "") ||
       anyDuplicated(names(model))) {
      stop("model must have unique, non-empty names")
    }

  }

  if(!is.null(start) && !is.list(start)) {
    stop("start must be NULL or a named list")
  }

  if(!is.null(control) && !is.list(control)) {
    stop("control must be NULL or a list")
  }

  if(is.null(control)) {
    control <- list()
  }

  # Two-step estimation uses the ordinary unconstrained pairwise estimator.
  if(method == "two-step") {

    if(!is.null(model)) {
      stop("model constraints are only available with method = 'one-step'")
    }

    if(!is.null(start)) {
      stop("start is only available with method = 'one-step'")
    }

    positive <- FALSE
    penalties <- FALSE

  }

  #### Check control parameters ####

  control$method <- method
  control$positive <- positive
  control$penalties <- penalties
  control$start <- start
  control <- lpoly_control(control)

  #### Create the dataList ####

  dataList <- create_lpoly_dataList(data = data,
                                    control = control)
  dataList$args <- args

  #### Create the model ####

  full_model <- create_lpoly_model(dataList = dataList,
                                   model = model,
                                   control = control)

  #### Create the manifold, transformation, and estimator structures ####

  modelInfo <- create_lpoly_modelInfo(dataList = dataList,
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
    print_lpoly_message("Fitting the model")
  }

  Optim <- fit_lpoly(dataList = dataList,
                     modelInfo = modelInfo,
                     method = method)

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
    inference <- compute_se_lpoly(dataList = dataList,
                                  modelInfo = modelInfo,
                                  Optim = Optim,
                                  parameters = parameters)
    inference$type <- "standard"
    result <- .store_uncertainty(result, inference)
  }

  #### Result ####

  return(result)

}
