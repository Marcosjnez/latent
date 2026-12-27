# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 21/08/2026
#'
#' Pearson Covariance or Correlation Matrix
#'
#' Estimate a covariance or correlation matrix and its asymptotic covariance
#' matrix from continuous data.
#'
#' @usage
#' lpearson(data, model = NULL, std.ov = FALSE,
#'          VCOV = "standard", likelihood = "normal",
#'          missing = "pairwise.complete.obs", se = TRUE,
#'          do.fit = TRUE,
#'          message = FALSE, control = NULL, ...)
#'
#' @param data A data frame or matrix containing numeric observed variables.
#' @param model Optional model specification reserved for internal model setup.
#' @param std.ov Logical. If \code{TRUE}, the observed variables are standardized
#'   before the sample matrix is returned, so the off-diagonal elements represent
#'   correlations rather than covariances.
#' @param VCOV Character string selecting the variance-covariance estimator.
#'   Available options are \code{"standard"} and \code{"robust"}.
#' @param likelihood Character string controlling the covariance denominator.
#'   Use \code{"normal"} for the maximum-likelihood denominator \eqn{N} and
#'   \code{"wishart"} for the usual sample-covariance denominator \eqn{N-1}.
#' @param missing Character string passed to \code{stats::cov()} to control the
#'   handling of missing values. \code{"fiml"} is treated as
#'   \code{"pairwise.complete.obs"} because FIML is handled at the CFA level.
#' @param se Logical. Compute and store the covariance matrix of the sample
#'   covariance/correlation estimates. With \code{FALSE}, the object is retained
#'   only as a fixed computational statistic.
#' @param do.fit Logical. If \code{FALSE}, return the prepared but unfitted
#'   \code{"latent"} object.
#' @param message Logical. Print progress messages during estimation.
#' @param control Optional list of internal controls. Custom starting values can
#'   be supplied through \code{control$start}.
#' @param ... Additional arguments reserved for future extensions.
#'
#' @details
#' For a complete sample of size \eqn{n>1}, let \eqn{X_c} contain the data
#' centered by column. The covariance estimates are
#' \deqn{S_{\rm normal}=X_c^\top X_c/n,\qquad
#'       S_{\rm wishart}=X_c^\top X_c/(n-1).}{
#'       S_normal = crossprod(X_c)/n; S_wishart = crossprod(X_c)/(n-1).}
#' With pairwise deletion, each covariance uses the means and sample size
#' from the rows observed on that pair. Complete-case deletion instead uses
#' one common set of rows. A single input row is treated as an uncentered
#' outer product with zero sampling uncertainty.
#'
#' For ordinary Pearson correlations use \code{std.ov = TRUE} and
#' \code{likelihood = "wishart"}. The covariance entries are divided by the
#' observed marginal standard deviations. With complete data, the
#' \code{"normal"} convention also multiplies the standardized entries by
#' \eqn{(n-1)/n}. With pairwise missing data the same multiplier uses the
#' respective pair's sample size. Only off-diagonal entries are free on the
#' standardized scale.
#'
#' Under multivariate normality the large-sample covariance of complete-data
#' covariance estimates \eqn{S_{ij}} and \eqn{S_{kl}} is estimated by
#' \eqn{(S_{ik}S_{jl}+S_{il}S_{jk})/n}. With pairwise missing data the
#' divisor is adjusted for how many rows the pairs share. The correlation
#' calculation also accounts for the estimated marginal variances.
#' \code{VCOV = "robust"} uses the empirical variation of observation-level
#' cross-products, allowing the fourth moments to differ from normal theory.
#'
#' @return An S4 object of class \code{"latent"}. The object contains the
#'   processed data in \code{dataList}, the parameter and optimization structures
#'   in \code{modelInfo}, the direct estimates in \code{Optim}, their sampling
#'   covariance in \code{uncertainty}, and the estimated parameter structures in
#'   \code{parameters} and \code{transformed_pars}.
#'
#' @examples
#' X <- HolzingerSwineford1939[c("x1", "x2", "x3")]
#' fit <- lpearson(X, likelihood = "wishart")
#' fit@transformed_pars$S
#' all.equal(unname(fit@transformed_pars$S), unname(cov(X)))
#'
#' fit_cor <- lpearson(X, std.ov = TRUE, likelihood = "wishart", VCOV = "robust")
#' fit_cor@transformed_pars$S
#' fit_cor@uncertainty$se
#' @seealso \code{\link{lmean}}, \code{\link{lmvnorm}}, \code{\link{lpoly}}
#'
#' @export
lpearson <- function(data,
                     model = NULL,
                     std.ov = FALSE,
                     VCOV = "standard",
                     likelihood = "normal",
                     missing = "pairwise.complete.obs",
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

  if(nrow(data) == 0L || ncol(data) == 0L) {
    stop("data must contain at least one observation and one variable")
  }

  if(is.null(colnames(data)) ||
     any(colnames(data) == "") ||
     anyDuplicated(colnames(data))) {
    stop("data must have unique, non-empty column names")
  }

  numeric_data <- vapply(data, is.numeric, logical(1L))
  if(!all(numeric_data)) {
    stop("All variables in data must be numeric")
  }

  if(!is.logical(std.ov) || length(std.ov) != 1L || is.na(std.ov)) {
    stop("std.ov must be TRUE or FALSE")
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

  VCOV <- match.arg(tolower(VCOV), c("standard", "robust"))
  likelihood <- match.arg(tolower(likelihood), c("normal", "wishart"))

  missing <- tolower(missing)
  if(missing == "fiml") {
    missing <- "pairwise.complete.obs"
  }

  missing_methods <- c("everything", "all.obs", "complete.obs",
                       "na.or.complete", "pairwise.complete.obs")

  if(!missing %in% missing_methods) {
    stop("Unknown missing-data method")
  }

  if(!is.null(control) && !is.list(control)) {
    stop("control must be NULL or a list")
  }

  if(is.null(control)) {
    control <- list()
  }

  #### Check control parameters ####

  control$std.ov <- std.ov
  control$VCOV <- VCOV
  control$se <- se
  control$propagate_uncertainty <- isTRUE(se)
  control$likelihood <- likelihood
  control$missing <- missing
  control <- lpearson_control(control)

  #### Create the dataList ####

  dataList <- create_lpearson_dataList(data = data,
                                       control = control)
  dataList$args <- args

  #### Create the model ####

  full_model <- create_lpearson_model(dataList = dataList,
                                      model = model,
                                      control = control)

  #### Create the manifold, transformation, and estimator structures ####

  modelInfo <- create_lpearson_modelInfo(dataList = dataList,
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
    print_lpearson_message("Fitting the model")
  }

  Optim <- fit_lpearson(dataList = dataList,
                        modelInfo = modelInfo)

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
    inference <- compute_se_lpearson(dataList = dataList,
                                     modelInfo = modelInfo,
                                     Optim = Optim,
                                     control = control)
    inference$type <- dataList$VCOV_type
    result <- .store_uncertainty(result, inference)
  }

  #### Result ####

  return(result)

}
