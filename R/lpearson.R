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

#### Function to create the dataList ####

create_lpearson_dataList <- function(data, control) {

  #### Sample covariance or correlation matrix ####

  if(control$missing %in% c("complete.obs", "na.or.complete")) {
    data <- data[complete.cases(data), , drop = FALSE]
    if(nrow(data) == 0L) stop("No complete observations remain")
  }
  sample_stats <- sample_lpearson(data = data,
                                  control = control)

  #### Result ####

  result <- list(data = data,
                 nobs = nrow(data),
                 nitems = ncol(data),
                 npatterns = nrow(data),
                 item_names = colnames(data),
                 S = sample_stats$S,
                 VCOV_type = sample_stats$VCOV_type,
                 likelihood = sample_stats$likelihood)

  return(result)

}

#### Function to create the model ####

create_lpearson_model <- function(dataList, model = NULL, control) {

  # Generate the model syntax and initial parameter values.

  #### Parameter-block names ####

  data_param <- create_lpearson_data_param(dataList = dataList,
                                            control = control)

  #### Model for the transformed parameters ####

  trans <- model_lpearson(dataList = dataList,
                          data_param = data_param,
                          control = control)

  #### Model for the parameters ####

  param <- constraints_lpearson(dataList = dataList,
                                data_param = data_param,
                                trans = trans,
                                control = control)

  #### Create the initial values for the parameters ####

  init_param <- start_lpearson(dataList = dataList,
                               data_param = data_param,
                               param = param,
                               trans = trans,
                               control = control)

  #### Custom initial values ####

  init_param <- custom_init_param(control$start, init_param)

  #### Result ####

  result <- list(param = param,
                 trans = trans,
                 init_param = init_param,
                 data_param = data_param,
                 control = control)

  return(result)

}

#### Function to create the modelInfo ####

create_lpearson_modelInfo <- function(dataList, full_model, control) {

  # Generate the manifold, transformation, estimator, and optimizer structures.

  list2env(full_model, envir = environment())

  #### Manifolds ####

  manifolds <- manifolds_lpearson(dataList = dataList,
                                  data_param = data_param,
                                  param = param,
                                  control = control)

  control_manifold <- create_manifolds(manifolds = manifolds,
                                       structures = param)

  #### Transformations ####

  transforms <- transformations_lpearson(dataList = dataList,
                                          data_param = data_param,
                                          trans = trans,
                                          control = control)

  control_transform <- create_transforms(transforms = transforms,
                                         structures = trans)

  #### Estimators ####

  estimators <- estimators_lpearson(dataList = dataList,
                                    data_param = data_param,
                                    trans = trans,
                                    control = control)

  control_estimator <- create_estimators(estimators = estimators,
                                         structures = trans)

  #### Pass the initial values to vectors ####

  inits <- create_init(trans, param, init_param,
                       control_transform = control_transform,
                       control = control)
  list2env(inits, envir = environment())

  #### Set up the optimizer ####

  control_optimizer <- control
  control_optimizer$parameters <- parameters
  control_optimizer$transparameters <- transparameters
  control_optimizer$init_param <- init_param
  control_optimizer$transparam2param <- trans2param-1L

  #### Result ####

  modelInfo <- list(param = param,
                    moment_estimator = "lpearson",
                    trans = trans,
                    nparam = nparam,
                    ntrans = ntrans,
                    parameters_labels = parameters_labels,
                    transparameters_labels = transparameters_labels,
                    propagate_uncertainty = isTRUE(control$propagate_uncertainty),
                    dof = dataList$npatterns-nparam,
                    control_manifold = control_manifold,
                    control_transform = control_transform,
                    control_estimator = control_estimator,
                    control_optimizer = control_optimizer)

  return(modelInfo)

}

#### Function to create the control list of optimization parameters ####

lpearson_control <- function(control) {

  # Auxiliary function for lpearson.R.

  if(is.null(control$subfix)) {
    control$subfix <- ""
  }

  if(is.null(control$opt)) {
    control$opt <- "lbfgs"
  }

  if(is.null(control$step_maxit)) {
    control$step_maxit <- 30L
  } else if(control$step_maxit < 1L) {
    stop("step_maxit must be an integer greater than 0")
  }

  if(is.null(control$c1)) {
    control$c1 <- 0.5
  } else if(control$c1 < 0) {
    stop("c1 must be a positive number")
  }

  if(is.null(control$c2)) {
    control$c2 <- 0.5
  } else if(control$c2 < 0) {
    stop("c2 must be a positive number")
  }

  if(is.null(control$step_eps)) {
    control$step_eps <- 1e-09
  } else if(control$step_eps < 0) {
    stop("step_eps must be a positive number")
  }

  if(is.null(control$df_eps)) {
    control$df_eps <- 1e-09
  } else if(control$df_eps < 0) {
    stop("df_eps must be a positive number")
  }

  if(is.null(control$M)) {
    control$M <- 100L
  } else if(control$M < 1L) {
    stop("M must be a positive integer")
  }

  if(is.null(control$eps)) {
    control$eps <- 1e-04
  } else if(control$eps < 0) {
    stop("eps must be a positive number")
  }

  if(is.null(control$ss_fac)) {
    control$ss_fac <- 2
  } else if(control$ss_fac <= 1) {
    stop("ss_fac must be larger than 1")
  }

  if(is.null(control$maxit)) {
    control$maxit <- 1000L
  } else if(control$maxit < 1L) {
    stop("maxit must be a positive integer")
  }

  if(is.null(control$tcg_maxit)) {
    control$tcg_maxit <- 10L
  } else if(control$tcg_maxit < 1L) {
    stop("tcg_maxit must be a positive integer")
  }

  if(is.null(control$ss)) {
    control$ss <- 0.001
  } else if(control$ss <= 0) {
    stop("ss must be a positive number")
  }

  # lpearson uses direct estimation and therefore a single start and core.
  control$rstarts <- 1L
  control$cores <- 1L

  #### Result ####

  return(control)

}

#### Auxiliary functions for create_lpearson_dataList ####

sample_lpearson <- function(data, control) {

  nobs <- nrow(data)

  if(nobs < 2L) {

    S <- t(as.matrix(data)) %*% as.matrix(data)
    VCOV_type <- "standard"
    likelihood <- "wishart"

  } else {

    S <- stats::cov(data, use = control$missing)
    VCOV_type <- control$VCOV
    likelihood <- control$likelihood

  }

  rownames(S) <- colnames(S) <- colnames(data)

  variances <- diag(S)
  # Each covariance uses its own number of available pairs.
  pairwise_normal <- likelihood == "normal" &&
    control$missing == "pairwise.complete.obs" && anyNA(data)
  if(pairwise_normal) {
    n_pair <- crossprod(!is.na(as.matrix(data)))
    if(any(n_pair < 2L)) stop("Each covariance needs at least two joint observations")
    S <- S*((n_pair-1L)/n_pair)
  }

  if(control$std.ov) {

    if(any(!is.finite(variances)) || any(variances <= 0)) {
      stop("Observed variables cannot be standardized because at least one variance is non-positive or non-finite")
    }

    S <- S/sqrt(outer(variances, variances))

  }

  # Preserve the existing lpearson convention: under the normal likelihood the
  # sample matrix uses N rather than N-1 in the denominator.
  if(likelihood == "normal" && !pairwise_normal) {
    S <- S*(nobs-1L)/nobs
  }

  #### Result ####

  result <- list(S = S,
                 VCOV_type = VCOV_type,
                 likelihood = likelihood)

  return(result)

}

#### Auxiliary functions for create_lpearson_model ####

create_lpearson_data_param <- function(dataList, control) {

  S_matrix <- paste0("S", control$subfix)

  #### Result ####

  result <- list(S_matrix = S_matrix)

  return(result)

}

model_lpearson <- function(dataList, data_param, control) {

  list2env(data_param, envir = environment())

  list_struct <- list(
    list(name = S_matrix,
         type = "matrix",
         dim = c(dataList$nitems, dataList$nitems),
         rownames = dataList$item_names,
         colnames = dataList$item_names,
         symmetric = TRUE)
  )

  #### Result ####

  result <- create_parameters(list_struct)

  return(result)

}

constraints_lpearson <- function(dataList, data_param, trans, control) {

  list2env(data_param, envir = environment())

  param <- trans

  if(control$std.ov) {
    diag(param[[S_matrix]]) <- "1"
  }

  #### Result ####

  return(param)

}

start_lpearson <- function(dataList, data_param, param, trans, control) {

  list2env(data_param, envir = environment())

  init_param <- vector("list", length = control$rstarts)

  for(rs in seq_len(control$rstarts)) {

    init_param[[rs]] <- list()
    init_param[[rs]][[S_matrix]] <- dataList$S
    dimnames(init_param[[rs]][[S_matrix]]) <- dimnames(trans[[S_matrix]])

  }

  #### Result ####

  return(init_param)

}

#### Auxiliary functions for create_lpearson_modelInfo ####

manifolds_lpearson <- function(dataList, data_param, param, control) {

  list2env(data_param, envir = environment())

  manifolds <- list(
    list(manifold = "euclidean",
         parameters = S_matrix)
  )

  #### Result ####

  return(manifolds)

}

transformations_lpearson <- function(dataList, data_param, trans, control) {

  #### Result ####

  return(list())

}

estimators_lpearson <- function(dataList, data_param, trans, control) {

  #### Result ####

  return(list())

}

#### Auxiliary functions for fitting and post-estimation ####

fit_lpearson <- function(dataList, modelInfo) {

  #### Identify the sample-matrix parameter block ####

  S_name <- names(modelInfo$trans)[startsWith(names(modelInfo$trans), "S")]

  if(length(S_name) != 1L) {
    stop("Unable to identify the Pearson covariance or correlation matrix")
  }

  S_labels <- c(modelInfo$trans[[S_name]])
  S_values <- c(dataList$S)

  #### Transformed parameters ####

  idx <- match(modelInfo$transparameters_labels, S_labels)

  if(anyNA(idx)) {
    stop("Unable to match the transformed Pearson parameters")
  }

  transparameters <- S_values[idx]
  names(transparameters) <- modelInfo$transparameters_labels

  #### Free parameters ####

  idx <- match(modelInfo$parameters_labels,
               modelInfo$transparameters_labels)

  if(anyNA(idx)) {
    stop("Unable to match the free Pearson parameters")
  }

  parameters <- transparameters[idx]
  names(parameters) <- modelInfo$parameters_labels

  #### Optimizer-style output ####

  Optim <- list(f = 0,
                elapsed = 0,
                parameters = parameters,
                transparameters = transparameters)

  #### Result ####

  return(Optim)

}

compute_se_lpearson <- function(dataList, modelInfo, Optim, control) {

  #### Variance-covariance matrix ####

  if(dataList$nobs < 2L) {

    VCOV <- matrix(0,
                   nrow = modelInfo$nparam,
                   ncol = modelInfo$nparam)

  } else if(dataList$VCOV_type == "standard" && anyNA(dataList$data) &&
            control$missing == "pairwise.complete.obs") {

    # Each pair of covariance estimates shares only the cases on which
    # both pairs were observed. Complete data give the usual divisor N.
    S <- dataList$S
    pairs <- which(lower.tri(S, diag = TRUE), arr.ind = TRUE)
    observed <- !is.na(as.matrix(dataList$data))
    observed_pairs <- observed[, pairs[, 1L], drop = FALSE] &
      observed[, pairs[, 2L], drop = FALSE]
    n <- colSums(observed_pairs)
    if(any(n < 2L)) stop("Each covariance needs at least two joint observations")
    VCOV <- asymptotic_normal(S)*crossprod(observed_pairs)/outer(n, n)

    if(control$std.ov) {
      # Apply the derivative of each correlation to its covariance and
      # the two marginal variances.
      variances <- which(pairs[, 1L] == pairs[, 2L])
      off_diag <- which(pairs[, 1L] != pairs[, 2L])
      D <- matrix(0, length(off_diag), nrow(pairs))
      row <- seq_along(off_diag)
      i <- pairs[off_diag, 1L]
      j <- pairs[off_diag, 2L]
      scale <- sqrt(diag(S)[i]*diag(S)[j])
      rho <- S[cbind(i, j)]/scale
      D[cbind(row, off_diag)] <- 1/scale
      D[cbind(row, variances[i])] <- -0.5*rho/diag(S)[i]
      D[cbind(row, variances[j])] <- -0.5*rho/diag(S)[j]
      VCOV <- D %*% VCOV %*% t(D)
    }

  } else if(dataList$VCOV_type == "standard") {

    VCOV <- asymptotic_normal(dataList$S,
                              cov = !control$std.ov,
                              diag = FALSE)/dataList$nobs

  } else if(dataList$VCOV_type == "robust") {

    VCOV <- asymptotic_general(as.matrix(dataList$data),
                               cov = !control$std.ov,
                               diag = FALSE)/dataList$nobs

  } else {

    stop("Unknown VCOV method")

  }

  if(nrow(VCOV) != length(modelInfo$parameters_labels) ||
     ncol(VCOV) != length(modelInfo$parameters_labels)) {
    stop("The variance-covariance matrix does not match the number of free Pearson parameters")
  }

  rownames(VCOV) <- colnames(VCOV) <- modelInfo$parameters_labels

  se <- sqrt(diag(VCOV))
  names(se) <- modelInfo$parameters_labels

  #### Result ####

  result <- list(VCOV = VCOV,
                 se = se)

  return(result)

}

print_lpearson_message <- function(msg) {

  w <- nchar(msg)+4L

  cat("\n", "+", strrep("-", w), "+\n",
      "|  ", msg, "  |\n",
      "+", strrep("-", w), "+\n\n", sep = "")

  #### Result ####

  return(invisible(NULL))

}
