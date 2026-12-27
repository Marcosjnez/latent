# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 17/08/2026
#'
#' Yule Correlation Matrix
#'
#' Estimate a matrix of pairwise Yule association coefficients and their
#' asymptotic standard errors from categorical data.
#'
#' @usage
#' lyule(data, model = NULL, do.fit = TRUE, control = NULL, ..., se = TRUE)
#'
#' @param data A data frame or matrix containing categorical observed variables.
#'   Factor, integer, logical, and numeric variables are supported by the
#'   underlying Yule association routine.
#' @param model Optional model specification reserved for internal model setup.
#' @param se Logical. Compute the sampling covariance and standard errors.
#' @param do.fit Logical. If \code{FALSE}, return the prepared but unfitted
#'   \code{"latent"} object.
#' @param control Optional list. \code{ipfp_maxit} (default 2000) and
#'   \code{ipfp_tol} (default \code{1e-12}) control the iterations that
#'   balance the contingency table. \code{pinv_tol} (default \code{1e-12})
#'   controls the pseudoinverse used to calculate sampling uncertainty.
#' @param ... Additional arguments reserved for future extensions.
#'
#' @details
#' For each pair, the jointly observed responses form an ordered contingency
#' table. The routine orders numeric categories by value and factors by their
#' level order. It drops empty margins for that pair. Iterative row and
#' column scaling seeks a table of probabilities \eqn{P} with uniform
#' margins while preserving the original table's association structure.
#' Zero cells stay zero during scaling.
#'
#' For \eqn{r} rows and \eqn{s} columns, let \eqn{u} and \eqn{v} be the
#' scores \eqn{1,\ldots,r} and \eqn{1,\ldots,s}, respectively, each centered
#' and scaled to variance one under its uniform margin. The coefficient is
#' \eqn{u^\top P v}{t(u) P v} when the uniform margins are attained.
#' It measures agreement in category order. For a positive two-by-two
#' table with odds ratio \eqn{\omega}, it is Yule's coefficient of
#' colligation, \eqn{(\sqrt{\omega}-1)/(\sqrt{\omega}+1)}.
#'
#' The diagonal of the association matrix is fixed to one. Each off-diagonal
#' standard error uses its pair's table and available sample size. The
#' standalone fit stores their squared standard errors in a diagonal
#' \code{fit@uncertainty$vcov}. Cross-pair sampling covariances are omitted.
#'
#' @return An S4 object of class \code{"latent"}. The object contains the
#'   processed data in \code{dataList}, the parameter and optimization structures
#'   in \code{modelInfo}, the direct estimates in \code{Optim}, their sampling
#'   covariance in \code{uncertainty}, and the estimated parameter structures in
#'   \code{parameters} and \code{transformed_pars}.
#'
#' @examples
#' fit <- lyule(values[c("A", "B")])
#' fit@transformed_pars$S
#' tab <- table(values$A, values$B)
#' odds <- tab[1, 1] * tab[2, 2] / (tab[1, 2] * tab[2, 1])
#' (sqrt(odds) - 1) / (sqrt(odds) + 1)
#' @seealso \code{\link{lpoly}}, \code{\link{lpearson}}
#'
#' @export
lyule <- function(data,
                  model = NULL,
                  do.fit = TRUE,
                  control = NULL,
                  ..., se = TRUE) {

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

  if(nrow(data) == 0L || ncol(data) == 0L) {
    stop("data must contain at least one observation and one variable")
  }

  if(is.null(colnames(data)) ||
     any(colnames(data) == "") ||
     anyDuplicated(colnames(data))) {
    stop("data must have unique, non-empty column names")
  }

  supported <- vapply(data, FUN = function(x) {
    is.factor(x) || is.numeric(x) || is.integer(x) || is.logical(x)
  }, FUN.VALUE = logical(1L))

  if(!all(supported)) {
    stop("All variables in data must be factor, numeric, integer, or logical")
  }

  if(!is.logical(do.fit) || length(do.fit) != 1L || is.na(do.fit)) {
    stop("do.fit must be TRUE or FALSE")
  }
  if(!is.logical(se) || length(se) != 1L || is.na(se)) {
    stop("se must be TRUE or FALSE")
  }

  if(!is.null(control) && !is.list(control)) {
    stop("control must be NULL or a list")
  }

  if(is.null(control)) {
    control <- list()
  }

  #### Check control parameters ####

  control <- lyule_control(control)

  #### Create the dataList ####

  dataList <- create_lyule_dataList(data = data,
                                    control = control)
  dataList$args <- args

  #### Create the model ####

  full_model <- create_lyule_model(dataList = dataList,
                                   model = model,
                                   control = control)

  #### Create the manifold, transformation, and estimator structures ####

  modelInfo <- create_lyule_modelInfo(dataList = dataList,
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

  fit_output <- fit_lyule(dataList = dataList,
                          modelInfo = modelInfo,
                          control = control,
                          se = se)

  Optim <- fit_output$Optim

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
    inference <- compute_se_lyule(dataList = dataList,
                                  modelInfo = modelInfo,
                                  yule_output = fit_output$yule_output)
    inference$type <- "standard"
    result <- .store_uncertainty(result, inference)
  }

  #### Result ####

  return(result)

}
