# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

# Tell Positron that list2env() creates data_param inside lcfa().
if(FALSE) data_param <- NULL

#'
#' Confirmatory Factor Analysis and Structural Equation Modeling
#'
#' Fit confirmatory factor analysis and latent-variable structural equation
#' models using lavaan model syntax and the optimization infrastructure of
#' \pkg{latent}.
#'
#' @usage
#' lcfa(data = NULL, model = NULL, estimator = "ml",
#'      ordered = FALSE, group = NULL,
#'      sample.cov = NULL, sample.mean = NULL, sample.nobs = NULL,
#'      positive = FALSE, penalties = FALSE,
#'      missing = "pairwise.complete.obs",
#'      std.lv = FALSE, std.ov = FALSE,
#'      meanstructure = TRUE,
#'      parameterization = NULL,
#'      likelihood = NULL, se = TRUE,
#'      control = NULL, message = FALSE,
#'      do.fit = TRUE, control.moments = NULL, ..., start = NULL)
#'
#' @param data Optional data frame or matrix containing the observed variables.
#'   If NULL, sample.cov and sample.nobs must be supplied.
#' @param model Confirmatory factor or latent structural equation model specified
#'   using lavaan syntax. With continuous ML, ULS, or DWLS, a regression such as
#'   \code{ability ~ age + education} estimates the effects of observed
#'   exogenous predictors on a latent factor. Both least-squares estimators
#'   support ordinal indicators with \code{ordered = TRUE} or \code{ordered = "yule"}.
#' @param estimator Estimation method. Available options include \code{"ml"},
#'   \code{"uls"}, and \code{"dwls"}. The value \code{"fiml"} requests
#'   direct pattern-likelihood FIML by default. See \code{missing} for
#'   the treatment of incomplete responses.
#' @param ordered Set to \code{FALSE} for continuous indicators, \code{TRUE}
#'   for polychoric correlations, or \code{"yule"} for Yule associations.
#' @param group Optional character string identifying the grouping variable.
#' @param sample.cov Optional sample covariance matrix or list of covariance
#'   matrices. Used when data is NULL. Models with observed predictors need
#'   the joint covariance matrix of the indicators and predictors, including
#'   their cross-covariances.
#' @param sample.mean Optional sample mean vector or list of vectors. Required
#'   when data is NULL and meanstructure = TRUE. Include the predictor means
#'   in a model with observed predictors.
#' @param sample.nobs Optional number of observations, or one value per group,
#'   used when data is NULL.
#' @param positive Logical. If \code{TRUE}, estimate the residual and latent
#'   covariance matrices using sparse Cholesky factors. Each free variance or
#'   covariance contributes one Euclidean coordinate. Zeros specified in the
#'   model apply to the covariance matrix itself.
#' @param penalties Logical value or list controlling regularization. With
#'   \code{positive = TRUE}, \code{penalties = TRUE} applies the \code{logdetR}
#'   penalty to the latent and residual correlation matrices.
#' @param missing Missing-data method. \code{"ml"} uses direct
#'   pattern-likelihood FIML. \code{"fiml"} first estimates saturated
#'   incomplete-data moments with \code{lmvnorm()} and then fits CFA as a
#'   deterministic multistep estimator. For ML with observed exogenous
#'   predictors, both \code{"ml"} and \code{"fiml"} use direct conditional
#'   FIML. For ULS and DWLS with predictors, \code{"pairwise.complete.obs"} uses
#'   the available responses and \code{"complete.obs"} uses complete cases.
#' @param std.lv Logical. Standardize latent variables.
#' @param std.ov Logical. Standardize observed variables. With direct or
#'   saturated-moment FIML, raw variables are standardized within
#'   substantive groups before missingness patterns are constructed;
#'   observed-variable means remain freely estimated.
#' @param meanstructure Logical. Estimate the observed-variable mean structure.
#' @param parameterization Optional parameterization specification.
#' @param likelihood Character string controlling the normal/Wishart likelihood
#'   convention.
#' @param se Logical or character. \code{TRUE}, \code{"standard"}, and
#'   \code{"information"} use standard sampling covariance matrices for the
#'   sample statistics. \code{"robust"} requests robust sampling covariance
#'   matrices where implemented. \code{FALSE} skips computation of the final
#'   CFA standard errors. Ordinary ML and direct FIML use information from the
#'   likelihood; multistep analyses propagate the covariance of their parent
#'   statistics with \code{se.multistep()}. For ULS and DWLS with predictors,
#'   sandwich standard errors propagate the full sampling covariance of the
#'   intercepts or thresholds, slopes, and residual covariances or correlations.
#'   For continuous indicators the default DWLS weights use normal-theory
#'   sampling variances. With raw data, \code{se = "robust"} uses empirical
#'   sampling variances for the weights as well as the empirical sampling
#'   covariance for the standard errors.
#'   Conditional Yule models use an empirical sampling covariance for both
#'   \code{"standard"} and \code{"robust"}. For ULS the sampling covariance
#'   is used only for the standard errors.
#' @param start Optional named list of starting values, for example
#'   \code{start = list(lambda = L)} for a loading matrix \code{L}. Supply
#'   a complete block or use names or dimnames to set individual entries.
#'   Unspecified entries and entries set to \code{NA} keep their generated
#'   starting values. The supplied values apply to each random start.
#' @param control Optional list of CFA optimization controls. These are
#'   separate from \code{control.moments}. The default optimizer is L-BFGS.
#' @param message Logical. Print progress messages.
#' @param do.fit Logical. Set to \code{FALSE} to return the model setup
#'   before estimation.
#' @param control.moments Optional named list passed as \code{control} to
#'   the sample-moment estimators (\code{lpoly()}, \code{lpearson()},
#'   \code{lmean()}, \code{lyule()}, or \code{lmvnorm()}). For example,
#'   \code{list(cores = 4L)} requests four OpenMP threads for \code{polyfast()}
#'   polychoric estimation. The two-step ACOV does not use \code{cores} or
#'   explicit OpenMP. NULL uses the moment estimators' own defaults, independently
#'   of \code{control}. Group suffixes and uncertainty
#'   propagation are set internally. This argument has no effect when no
#'   separate \pkg{latent} moment estimator is fitted (for example, supplied
#'   sample moments, direct FIML, or ULS and DWLS with observed predictors).
#' @param ... Additional arguments passed to lavaan and the sample-statistic
#'   estimators where applicable.
#'
#' @details
#' In a continuous measurement model, each person's response vector satisfies
#' \deqn{y=\nu+\Lambda\eta+\epsilon.}{y = nu + Lambda eta + epsilon.}
#' Rows of the loading matrix correspond to indicators and columns to factors.
#' With factor mean \eqn{\mu_\eta}, covariance \eqn{\Sigma_\eta} and residual
#' covariance \eqn{\Theta}, the implied response covariance is
#' \deqn{\Sigma_y=\Lambda\Sigma_\eta\Lambda^\top+\Theta.}{
#' Sigma_y = Lambda Sigma_eta Lambda' + Theta.}
#' Thus an indicator pair can covary through a common factor or an explicitly
#' modeled residual covariance. The syntax \code{f =~ y1 + y2 + y3} specifies
#' loadings, \code{y1 ~~ y2} a residual covariance and \code{f ~ x} a
#' regression on an observed predictor. With the usual lavaan marker-variable
#' identification the first loading fixes the factor's units. With
#' \code{std.lv = TRUE}, the latent variance (disturbance variance for a
#' regressed factor) sets its scale instead.
#'
#' For a complete continuous response, the Gaussian negative log likelihood,
#' apart from constants, contributes
#' \deqn{\tfrac12\{\log|\Sigma_y|+(y-\mu_y)^\top\Sigma_y^{-1}(y-\mu_y)\}.}{
#' (log det(Sigma_y) + (y - mu_y)' solve(Sigma_y) (y - mu_y)) / 2.}
#' With predictors use the conditional mean and covariance described below.
#' Direct FIML uses each person's observed response subvector and the matching
#' rows and columns of the fitted moments. Least squares instead compares
#' observed statistics \eqn{s} to the model predictions \eqn{m} using
#' \eqn{(s-m)^\top W(s-m)/2}{(s - m)' W (s - m) / 2}. The vector and weights
#' follow the estimator's representation of means, covariance entries or
#' ordinal statistics. When a symmetric covariance matrix is compared in full,
#' an off-diagonal discrepancy appears at both symmetric positions.
#'
#' With \code{positive = TRUE}, the optimizer stores the free lower-triangular
#' Cholesky entries in column order. Free diagonal entries are log pivots.
#' Rows with a fixed variance are scaled to that variance and have no free
#' pivot. Fixed off-diagonal entries in a partially free matrix must be zero.
#' A covariance label can be shared when it has the same Cholesky mapping,
#' as with equal variances in a diagonal residual matrix or identical
#' covariance matrices across groups.
#'
#' The \code{xpsi} and \code{xtheta} entries of \code{start} accept
#' compact coordinate vectors or square factors \eqn{X} representing
#' \code{crossprod(X)}. For multiple groups, append the group label to the
#' block name, for example \code{xtheta.Pasteur}.
#'
#' Positive polychoric and Yule models fit correlations, as does DWLS with
#' standardized Pearson correlations. The loadings and residual covariances
#' are on the response scale. Fitted correlations standardize the implied
#' covariance on that scale. For marginal Yule and standardized Pearson correlations,
#' a residual variance without an explicit fixed value is set to one to
#' identify the response scale. Standardized Pearson DWLS retains the
#' diagonal of the supplied or estimated sample statistic, including the
#' finite-sample scaling for the normal likelihood.
#'
#' Fitted objects retain the estimated factor order and signs. For a sorted
#' display, use \code{latInspect()} with \code{sort = TRUE}. Standard errors
#' are computed in the original coordinates.
#'
#' The model-implied observed means are computed as
#' \deqn{\widehat{\mu}_y=\nu+\Lambda\mu_\eta,}
#' where \eqn{\nu} contains observed-variable intercepts and \eqn{\mu_\eta}
#' contains latent-factor means. With latent structural regressions,
#' \deqn{\eta=\alpha+B\eta+\zeta,}
#' define \eqn{A=(I-B)^{-1}}. The total latent moments are then
#' \deqn{\mu_\eta=A\alpha}
#' and
#' \deqn{\Sigma_\eta=A\Psi A^T.}
#' Thus, \eqn{\alpha} contains structural intercepts and \eqn{\Psi}
#' contains latent disturbance covariances whenever \eqn{B} is nonzero.
#' In CFA, \eqn{B=0}, so \eqn{A=I}, \eqn{\mu_\eta=\alpha}, and
#' \eqn{\Sigma_\eta=\Psi}. For ordinal models, standardized model
#' thresholds are computed from the unstandardized thresholds, model-implied
#' means, and model-implied variances.
#'
#' With observed exogenous predictors \eqn{x}, the structural equation is
#' \deqn{\eta=\alpha+B\eta+\Gamma x+\zeta.}
#' Rows of \code{Gamma} correspond to factors and columns to predictors.
#' The conditional response intercept is \eqn{\nu+\Lambda A\alpha}, the
#' response slopes are \eqn{\Lambda A\Gamma}, and the conditional response
#' covariance is \eqn{\Lambda A\Psi A^T\Lambda^T+\Theta}.
#' \code{latInspect(fit, "Gamma", sort = FALSE)} returns the direct effects
#' in model order. \code{latInspect(fit, "slopes")} returns their implied
#' effects on the indicators. Use \code{start = list(Gamma = G)} for a
#' starting matrix. With \code{meanstructure = FALSE}, ML centers the
#' predictors and profiles out the response intercepts. Continuous ULS and DWLS
#' retain the unrestricted first-stage intercepts at zero predictor values.
#' In a multigroup model, specify a fixed-zero path such as
#' \code{eta ~ 0*age} in a group with no predictor effects.
#' Numeric columns, including precomputed contrasts and spline basis
#' columns, can be predictors. \code{std.ov = TRUE} standardizes the
#' continuous responses and retains the supplied predictor units. Rows with
#' missing predictor values are excluded.
#'
#' Conditional ULS and DWLS compare first-stage response regressions with the
#' slopes and residual covariances implied by the factor model. With ordinal
#' indicators the fitted statistics are the probit thresholds and slopes
#' and the predictor-adjusted associations between items. With
#' \code{ordered = TRUE} these are residual polychoric correlations.
#' With \code{ordered = "yule"}, the marginal category probabilities follow
#' ordinal probit regressions. For each item pair the joint probabilities
#' have those margins and common odds ratios across predictor values.
#' Balancing the fitted table to uniform margins gives the Yule coefficient
#' used in the factor model. For binary items this is Yule's Y.
#' Factor-implied correlations therefore describe association on the Yule
#' scale. Each pair must have enough jointly observed responses to identify
#' finite odds ratios. Perfect association can preclude a finite estimate.
#' DWLS uses the inverse sampling variance of each statistic.
#' The joint sampling covariance includes uncertainty from fitting the margins.
#' ULS gives unit weight to each
#' distinct statistic, counting each residual covariance or correlation once.
#' Under the theta parameterization, each indicator
#' slope is divided by the conditional standard deviation of its underlying
#' response. \code{latInspect(fit, "slopes")} reports the slopes on this
#' probit scale.
#' For example, with underlying response intercept \eqn{a_j}, slope vector
#' \eqn{d_j}, conditional standard deviation \eqn{\sigma_j} and cutpoint
#' \eqn{\kappa_{jc}}, the cumulative probability for category \eqn{c} is
#' \deqn{\Pr(Y_j\le c\mid x)=\Phi\{(\kappa_{jc}-a_j-d_j^\top x)/\sigma_j\}.}{
#' P(Y_j <= c | x) = pnorm((cutpoint - intercept - slopes' x) / sd).}
#' Here \eqn{\Phi} is the standard normal distribution function.
#'
#' Direct FIML creates one likelihood contribution for every missingness
#' pattern and substantive group. Saturated-moment FIML instead stores one
#' \code{lmvnorm} source object in \code{extra}; its uncertainty is propagated
#' automatically.
#'
#' @return An S4 object of class \code{"lcfa"} for ordinary likelihood
#'   analyses and conditional ULS or DWLS, or \code{"multistep_lcfa"} when at
#'   least one parent object is marked for uncertainty propagation.
#'
#' @examples
#' set.seed(1)
#' HS <- HolzingerSwineford1939
#' model <- 'visual =~ x1 + x2 + x3 + x4
#'           visual ~ ageyr'
#' fit <- lcfa(data = HS, model = model, se = FALSE)
#' latInspect(fit, "Gamma", sort = FALSE)   # Age effect on the factor
#' latInspect(fit, "slopes", sort = FALSE)  # Age effects on the indicators
#'
#' # Ordinal ULS using the first three indicators
#' items <- c("x1", "x2", "x3")
#' binary <- as.data.frame(lapply(HS[items], function(x) as.integer(x > median(x))))
#' ordinal <- lcfa(data = binary, model = "visual =~ x1 + x2 + x3",
#'                 estimator = "uls", ordered = TRUE, se = FALSE)
#' latInspect(ordinal, "implied.thresholds")
#'
#' @export
lcfa <- function(data = NULL, model = NULL, estimator = "ml",
                 ordered = FALSE, group = NULL,
                 sample.cov = NULL, sample.mean = NULL, sample.nobs = NULL,
                 positive = FALSE, penalties = FALSE,
                 missing = "pairwise.complete.obs",
                 std.lv = FALSE, std.ov = FALSE,
                 meanstructure = TRUE,
                 parameterization = NULL,
                 likelihood = NULL, se = TRUE,
                 control = NULL, message = FALSE,
                 do.fit = TRUE, control.moments = NULL,
                 ..., start = NULL) {

  #### Store original call ####

  mc <- match.call(expand.dots = TRUE)
  args <- .matched_arguments(match.call(expand.dots = FALSE), environment())

  #### Check input arguments ####

  if("sort" %in% names(list(...))) {
    stop("sort is only available in latInspect().")
  }

  if(is.null(data) && is.null(sample.cov)) {
    stop("Either data or sample.cov must be provided")
  }

  if(!is.null(data) && !is.data.frame(data) && !is.matrix(data)) {
    stop("data must be NULL, a data.frame, or a matrix")
  }

  if(is.matrix(data)) {
    data <- as.data.frame(data)
  }

  if(is.null(model)) {
    stop("model must contain a factor or latent structural equation model specified with lavaan syntax")
  }

  if(!is.null(control) && !is.list(control)) {
    stop("control must be NULL or a list")
  }

  if(is.null(control)) {
    control <- list()
  }

  start <- .start_from_control(start, control)
  control$start <- NULL

  control.moments <- normalize_control_moments(control.moments)

  missing_was_supplied <- !missing(missing)
  estimator <- tolower(estimator)
  missing <- tolower(missing)

  if(estimator == "fiml") {
    estimator <- "ml"
    if(!missing_was_supplied) missing <- "ml"
  }

  se_control <- normalize_lcfa_se(se)
  sample_se <- se_control$sample
  compute_se <- se_control$compute

  if(isTRUE(ordered)) {

    cor <- "poly"
    std.ov <- TRUE

    if(positive) {
      control$deltaparam <- FALSE
      std.lv <- TRUE
    } else {
      control$deltaparam <- TRUE
    }

  } else if(is.character(ordered) &&
            length(ordered) == 1L &&
            tolower(ordered) == "yule") {

    cor <- "yule"
    std.ov <- TRUE
    control$deltaparam <- !positive

  } else if(isFALSE(ordered)) {

    cor <- "pearson"

  } else {

    stop("ordered must be FALSE, TRUE, or 'yule'")

  }

  if(is.null(likelihood)) {
    likelihood <- "normal"
  }

  if(!is.character(likelihood) ||
     length(likelihood) != 1L ||
     is.na(likelihood)) {
    stop("likelihood must be a single character string")
  }

  likelihood <- tolower(likelihood)

  if(missing %in% c("ml", "fiml")) {

    if(is.null(data)) {
      stop("missing = '", missing, "' requires raw data")
    }

    if(!isFALSE(ordered)) {
      stop("missing = '", missing, "' currently requires continuous variables")
    }

    if(likelihood != "normal") {
      stop("missing = '", missing, "' requires likelihood = 'normal'")
    }

    meanstructure <- TRUE

  }

  if(is.null(data)) {

    if(meanstructure && is.null(sample.mean)) {
      stop("sample.mean= argument is missing, but model contains mean/intercept parameters.")
    }

    if(is.null(sample.nobs)) {
      stop("sample.nobs must be supplied when data is NULL")
    }

    if(!isFALSE(ordered)) {
      stop("ordered models require raw data")
    }

    if(sample_se == "robust") {
      stop("se = 'robust' requires raw data")
    }

  }

  #### Check control parameters ####

  control$ordered <- ordered
  control$std.lv <- std.lv
  control$std.ov <- std.ov
  control$positive <- positive
  control$penalties <- penalties
  control$estimator <- estimator
  control$meanstructure <- meanstructure
  control$missing <- missing
  control$sample_se <- sample_se
  control <- lcfa_control(control)

  #### Create the dataList ####

  dataList <- create_lcfa_dataList(data = data,
                                   model = model,
                                   cor = cor,
                                   estimator = estimator,
                                   ordered = ordered,
                                   group = group,
                                   sample.cov = sample.cov,
                                   sample.mean = sample.mean,
                                   sample.nobs = sample.nobs,
                                   positive = positive,
                                   penalties = penalties,
                                   missing = missing,
                                   std.lv = std.lv,
                                   std.ov = std.ov,
                                   se = sample_se,
                                   message = message,
                                   likelihood = likelihood,
                                   meanstructure = meanstructure,
                                   args = args,
                                   control = control,
                                   control.moments = control.moments,
                                   ...)

  conditional_ls <- length(dataList$dwls_x) > 0L
  if(sample_se == "robust" && !conditional_ls &&
     !(missing %in% c("ml", "fiml")) && (meanstructure || cor != "pearson")) {
    warning("Robust sampling covariance is currently implemented only for ",
            "Pearson covariance/correlation statistics. Sample means, ",
            "polychoric correlations, and Yule correlations use their ",
            "standard covariance matrices.")
  }

  #### Create the model ####

  full_model <- create_lcfa_model(dataList = dataList,
                                  model = model,
                                  control = control,
                                  start = start)
  list2env(full_model, envir = environment())
  dataList$data_param <- data_param

  #### Create the manifold, transformation, and estimator structures ####

  modelInfo <- create_lcfa_modelInfo(dataList = dataList,
                                     full_model = full_model,
                                     control = control)

  #### Previous sample-statistic models ####

  previous_models <- previous_models_lcfa(dataList)

  propagate <- vapply(previous_models,
                      FUN = \(x) isTRUE(x@modelInfo$propagate_uncertainty),
                      FUN.VALUE = logical(1L))

  numeric_multistep <- isTRUE(dataList$sample_stats_only) && !conditional_ls &&
    dataList$estimator %in% c("uls", "dwls")

  object_class <- if(any(propagate) || numeric_multistep) {
    "multistep_lcfa"
  } else {
    "lcfa"
  }

  if(sample_se == "robust" && !conditional_ls && identical(object_class, "lcfa")) {
    stop("Robust standard errors are not yet implemented for ordinary lcfa ",
         "likelihood models. Use information standard errors, or a multistep ",
         "analysis whose parent statistic supplies a robust VCOV matrix.")
  }

  modelInfo$propagate_uncertainty <- TRUE
  modelInfo$step_labels <- modelInfo$parameters_labels

  #### Fit the model ####

  if(!do.fit) {

    result <- new(object_class,
                  version          = as.character(packageVersion("latent")),
                  call             = mc,
                  timing           = numeric(),
                  dataList         = dataList,
                  modelInfo        = modelInfo,
                  Optim            = list(),
                  parameters       = list(),
                  transformed_pars = list(),
                  extra            = previous_models)

    #### Result ####

    return(result)

  }

  if(message) {
    print_lcfa_message("Fitting the model")
  }

  modelInfo$control_optimizer$cores <-
    min(modelInfo$control_optimizer$rstarts,
        modelInfo$control_optimizer$cores)

  Optim <- optimizer(control_manifold = modelInfo$control_manifold,
                     control_transform = modelInfo$control_transform,
                     control_estimator = modelInfo$control_estimator,
                     control_optimizer = modelInfo$control_optimizer)

  names(Optim$parameters) <- modelInfo$parameters_labels
  names(Optim$transparameters) <- modelInfo$transparameters_labels

  if(!is.null(Optim$g)) names(Optim$g) <- modelInfo$parameters_labels
  if(!is.null(Optim$rg)) names(Optim$rg) <- modelInfo$parameters_labels
  if(!is.null(Optim$dir)) names(Optim$dir) <- modelInfo$parameters_labels

  #### Process the outputs ####

  transformed_pars <- fill_in(modelInfo$trans,
                              Optim$transparameters)

  parameters <- transformed_pars[names(modelInfo$param)]

  #### latent object ####

  result <- new(object_class,
                version          = as.character(packageVersion("latent")),
                call             = mc,
                timing           = Optim$elapsed,
                dataList         = dataList,
                modelInfo        = modelInfo,
                Optim            = Optim,
                parameters       = parameters,
                transformed_pars = transformed_pars,
                extra            = previous_models)

  #### Standard errors ####

  if(compute_se) {

    if(message) {
      print_lcfa_message("Computing standard errors")
    }

    result <- .fit_with_uncertainty(result,
                                    type = if(sample_se == "robust") "robust" else "information",
                                    parameters = modelInfo$parameters_labels)
    result@modelInfo$inference$sample_se <- sample_se

  }

  #### Result ####

  return(result)

}
