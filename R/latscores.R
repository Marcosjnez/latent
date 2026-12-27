# Factor scores for latent: closed-form estimates and prediction errors.
# Works both in R/ and via source("latscores.R") after library(latent).

if (!methods::isClass("latent")) {
  if (!requireNamespace("latent", quietly = TRUE)) {
    stop("Install latent before sourcing latscores.R.")
  }
}
if (!methods::isClass("latscores")) {
  methods::setClass("latscores", contains = "latent")
}

#' Factor Scores and Their Prediction Errors
#'
#' Compute continuous factor scores from a fitted lcfa or lefa model, using
#' closed-form weights. No numerical optimization or score Hessian is needed.
#'
#' @param fit A fitted lcfa or lefa object.
#' @param data Raw observations; NULL uses the original fitting data. A matrix
#'   or data frame is accepted. For multiple groups, use the fitting group
#'   column, or a named list of matrices/data frames (one per fitted group).
#'   Columns are matched by name. For a conditional model, include the fitted
#'   exogenous predictors. In an unnamed matrix, supply the indicators in model
#'   order followed by the predictors in the column order of Gamma.
#' @param method One of "regression", "tenBerge", "Bartlett", "Harman", or
#'   "Green", ignoring case. "determinant", "Krijnen", and "McDonald" are
#'   aliases for tenBerge; "OLS" is an alias for Harman.
#' @param se Logical. Store model-based prediction errors. These treat fitted
#'   measurement-model parameters as fixed; they do not include uncertainty
#'   from estimating loadings, covariances, means, or standardization constants.
#' @param missing "patterns" uses each person's observed indicators;
#'   "complete" returns NA scores for incomplete rows without deleting them.
#'   Regression permits any pattern, including no observed indicators (the
#'   fitted latent mean at that person's predictor values). Missing exogenous
#'   predictors give missing scores and prediction errors for that row.
#'   Other methods require full column rank within every
#'   scored pattern and stop if that requirement is not met.
#' @param center,scale Optional raw-data centering and scaling constants, as
#'   vectors in indicator order (or named vectors), or lists by fitted group.
#'   Scalars are recycled. Defaults reproduce the fitted model's scale and
#'   fitted observed means, using training data, never the new scoring sample.
#'   Explicit values override these defaults: scores are computed from
#'   sweep(sweep(data, 2, center, "-"), 2, scale, "/"). For a covariance-only
#'   fit without recorded means, supply center (0 for already centered data).
#' @param do.fit Logical. FALSE prepares the dataList and modelInfo only.
#' @param message Logical. Print a short progress message.
#' @param control Optional list; tol (default 1e-10) controls relative matrix
#'   rank/positive-definiteness checks. No optimizer settings are needed.
#'
#' @details
#' Let \eqn{\Lambda} be the loadings, \eqn{\Phi} the total latent covariance
#' and \eqn{\Theta} the residual covariance, so that
#' \eqn{\Sigma=\Lambda\Phi\Lambda^\top+\Theta}{Sigma = Lambda Phi Lambda' + Theta}.
#' Given indicator and factor means \eqn{\mu_y} and \eqn{\mu_\eta}, a
#' matrix of scoring weights \eqn{W} yields the prediction
#' \deqn{\widehat{\eta}=\mu_\eta+W^\top(y-\mu_y).}{
#' predicted factor = factor mean + W' (response - response mean).}
#' With missing indicators, the loadings, indicator covariance and residual
#' covariance are restricted to the indicators observed for that person.
#'   With exogenous predictors, the latent mean adds
#'   \eqn{(I-B_{struct})^{-1}\Gamma x}. The observed mean adds this same
#'   offset multiplied by the loading matrix.
#'   With \code{meanstructure = FALSE}, ML centers predictors on their fitted
#'   group means. Conditional ULS and DWLS use the first-stage regression intercepts
#'   at zero predictor values. Predictors retain their original units when
#'   responses are standardized.
#'
#' Regression uses \eqn{W=\Sigma^{-1}\Lambda\Phi}{W = solve(Sigma, Lambda) Phi}
#' and minimizes mean squared linear prediction error. Bartlett uses
#' \eqn{W=\Sigma^{-1}\Lambda(\Lambda^\top\Sigma^{-1}\Lambda)^{-1}}{
#' W = solve(Sigma, Lambda) solve(Lambda' solve(Sigma, Lambda))}.
#' Harman uses \eqn{W=\Lambda(\Lambda^\top\Lambda)^{-1}}{
#' W = Lambda solve(Lambda' Lambda)}. In the latter two cases
#' \eqn{W^\top\Lambda=I}{W' Lambda = I}, yielding conditionally unbiased
#' scores. Green and ten Berge preserve the model factor covariance,
#' \eqn{W^\top\Sigma W=\Phi}{W' Sigma W = Phi}. Green minimizes the
#' trace of the prediction-error covariance subject to this constraint.
#' The two rules coincide for orthonormal factors. The empirical covariance
#' of a finite sample of predicted scores can differ from \eqn{\Phi}.
#' To construct these weights, write \eqn{\Sigma=LL^\top}{Sigma = L L'}
#' for its lower Cholesky factorization and let \eqn{H} be the symmetric
#' square root of \eqn{\Phi}. For ten Berge take the thin singular value
#' decomposition of \eqn{L^{-1}\Lambda H}{solve(L, Lambda) H}.
#' For Green replace \eqn{H} in this decomposition by \eqn{\Phi H}{Phi H}.
#' If \eqn{U} and \eqn{V} are the left and right singular vectors, both
#' rules then give \eqn{W=L^{-\top}UV^\top H}{W = solve(t(L), U V' H)}.
#'
#' For every method, put \eqn{D=W^\top\Lambda-I}{D = W' Lambda - I}. The
#' model-based prediction-error covariance and standard errors are
#' \deqn{E=D\Phi D^\top+W^\top\Theta W,\qquad
#'       \mathrm{SE}_j=\sqrt{E_{jj}}.}{
#' E = D Phi D' + W' Theta W; SE[j] = sqrt(E[j,j]).}
#' They describe error in predicting a person's factor scores with model
#' parameters held fixed. Under Gaussian regression scoring, \eqn{E} also
#' equals the posterior covariance of the factors given the observed responses.
#'
#' Only one small covariance matrix is stored per group/missingness pattern.
#' No covariance matrix of dimension (number of people times factors)^2 is
#' constructed. se() and vcov() use dedicated methods rather than the generic
#' multistep/multistage parameter-estimation machinery.
#'
#' Native factor order and signs are retained in all slots, as in lcfa/lefa.
#' latInspect(..., sort = TRUE) applies the source model's display ordering
#' and signs. se() and vcov() retain native coordinates.
#'
#' The formulas require continuous responses. Ordinal/polychoric/Yule models
#' are rejected because scoring numeric category codes is not equivalent to
#' scoring the model's underlying continuous responses.
#'
#' @return An S4 latscores object inheriting from latent, with dataList,
#'   modelInfo, Optim, parameters, transformed_pars, uncertainty, and extra slots.
#'   parameters$scores is the score matrix for a single group; multiple-group
#'   blocks are named scores.<group>. Optim$weights contains weight matrices
#'   by group and observed-data pattern, in model units. uncertainty$se is
#'   the labeled prediction-error SE vector. uncertainty$vcov holds small
#'   prediction-error covariance matrices by group and observed-data pattern.
#'   Optim$case_pattern identifies the block belonging to each person.
#'   \code{latInspect(fs, "table_se")} returns score-shaped SE matrices.
#'   extra$model retains fit. With se = FALSE, se() can compute SEs later.
#'
#' @references
#' Green (1969). Best linear composites with a specified structure.
#' \doi{10.1007/BF02289359}
#'
#' Krijnen, Wansbeek, and ten Berge (1996). Best linear predictors for factor
#' scores. \doi{10.1080/03610929608831883}
#'
#' ten Berge, Krijnen, Wansbeek, and Shapiro (1999). Some new results on
#' correlation-preserving factor scores prediction methods.
#' \doi{10.1016/S0024-3795(97)10007-6}
#'
#' @examples
#' fit <- lcfa(data = HolzingerSwineford1939,
#'             model = "visual =~ x1 + x2 + x3 + x4", se = FALSE)
#' people <- HolzingerSwineford1939[1:4, ]
#' people$x1[2] <- NA
#' fs <- latscores(fit, data = people, method = "regression")
#' latInspect(fs, "scores", sort = FALSE)
#' vcov(fs, person = 1)  # Prediction-error variance using all four indicators
#' vcov(fs, person = 2)  # Prediction-error variance with x1 missing
#' @export
latscores <- function(fit, data = NULL, method = "regression", se = TRUE,
                      missing = "patterns", center = NULL, scale = NULL,
                      do.fit = TRUE, message = FALSE, control = NULL) {

  if (!inherits(fit, "lcfa") && !inherits(fit, "lefa")) {
    stop("fit must be a fitted lcfa or lefa object.")
  }
  if (!length(fit@Optim$transparameters)) stop("The input model is unfitted.")
  if (identical(fit@Optim$convergence, FALSE)) {
    warning("The input model did not converge; inspect it before using scores.")
  }
  for (x in list(se, do.fit, message)) {
    if (!is.logical(x) || length(x) != 1L || is.na(x)) {
      stop("se, do.fit, and message must be TRUE or FALSE.")
    }
  }
  if (!is.character(method) || length(method) != 1L || is.na(method)) {
    stop("method must be a single character string.")
  }
  method <- switch(tolower(method), regression = "regression",
                   tenberge =, determinant =, krijnen =, mcdonald = "tenBerge",
                   bartlett = "Bartlett", harman =, ols = "Harman",
                   green = "Green", stop("Unknown factor-score method."))
  missing <- match.arg(missing, c("patterns", "complete"))
  if (is.null(control)) control <- list()
  if (!is.list(control) || (length(control) &&
      (is.null(names(control)) || anyDuplicated(names(control)) ||
       any(!names(control) %in% "tol")))) {
    stop("control must be a list containing only tol.")
  }
  if (is.null(control$tol)) control$tol <- 1e-10
  if (!is.numeric(control$tol) || length(control$tol) != 1L ||
      !is.finite(control$tol) || control$tol <= 0 || control$tol >= 1) {
    stop("control$tol must be a number strictly between 0 and 1.")
  }
  control <- c(control, list(method = method, missing = missing, se = se,
                             opt = "analytic", rstarts = 1L, cores = 1L))
  .latscores_register()
  mc <- match.call()
  start <- proc.time()[["elapsed"]]

  dataList <- create_latscores_dataList(fit, data, center, scale, control)
  modelInfo <- create_latscores_modelInfo(dataList, control)
  result <- methods::new("latscores", version = fit@version, call = mc,
                         timing = numeric(), dataList = dataList,
                         modelInfo = modelInfo, Optim = list(),
                         parameters = list(), transformed_pars = list(),
                         extra = list(model = fit))
  if (!do.fit) return(result)
  if (message) cat("Computing", method, "factor scores.\n")

  output <- fit_latscores(dataList, modelInfo)
  result@parameters <- result@transformed_pars <- output$scores
  result@Optim <- output$Optim
  result@modelInfo$control_optimizer$parameters <- list(output$Optim$parameters)
  result@modelInfo$control_optimizer$transparameters <- list(output$Optim$transparameters)
  result@modelInfo$control_optimizer$init_param <- list(output$scores)
  result@modelInfo$control_optimizer$transparam2param <- seq_along(output$Optim$parameters) - 1L
  result@dataList$npatterns <- lapply(output$Optim$patterns, length)
  if (se) result <- utils::getFromNamespace(".store_uncertainty", "latent")(
    result, compute_se_latscores(result))
  result@timing <- result@Optim$elapsed <- proc.time()[["elapsed"]] - start
  result
}

# When sourced separately, use the helpers in the installed package.
if (!isNamespace(environment())) {
  environment(latscores) <- asNamespace("latent")
}
