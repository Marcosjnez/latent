# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026
#'
#' Latent Class and Hidden Markov Models
#'
#' Estimate latent class models with continuous and categorical indicators, with
#' optional covariates and distal outcomes. For repeated observations, estimate a
#' hidden Markov model with constant or covariate-dependent transition probabilities.
#'
#' @description
#' \code{lca()} estimates latent class models in which the measurement model may
#' contain Gaussian indicators, multinomial indicators, or both. Class membership
#' probabilities can be unconditional or modeled as a softmax transformation
#' of observed covariates. Distal outcomes can also be included and modeled
#' conditionally on the latent classes. The function supports one-step
#' estimation, Bakk--Kuha two-step estimation, ML three-step estimation with
#' modal or proportional classification, and class enumeration by passing several
#' values to \code{nclasses}.
#'
#' @usage
#' lca(data, nclasses = 1L, gaussian = NULL, multinomial = NULL,
#'     covariates = NULL, outcomes = NULL, model = NULL, weights = NULL,
#'     adjustment = "bk", classification = "modal", penalties = TRUE,
#'     start = NULL, control = NULL, do.fit = TRUE, verbose = TRUE,
#'     time = NULL, id = NULL, se = FALSE, transition = NULL)
#'
#' @param data A \code{data.frame} containing the observed variables. Variables
#'   listed in \code{gaussian} and/or \code{multinomial} are used as indicators.
#'   Variables listed in \code{covariates} are used to predict class membership.
#'   Variables listed in \code{outcomes} are treated as distal outcomes.
#' @param nclasses A positive integer giving the number of latent classes. If a
#'   vector of positive integers is supplied, one model is fitted for each value
#'   and the result is returned as a list of fitted models (class enumeration).
#' @param gaussian Optional character vector with the names of variables in
#'   \code{data} to be modeled as Gaussian indicators. These variables are
#'   modeled with class-specific means and variances. If residual covariance
#'   terms involving Gaussian indicators are specified in \code{model}, the
#'   corresponding variables are modeled jointly with a class-specific
#'   multivariate Gaussian distribution.
#' @param multinomial Optional character vector with the names of variables in
#'   \code{data} to be modeled as multinomial indicators. These variables are
#'   converted to factors internally. The first factor level is used as the
#'   reference category for the softmax transformation. Variables with more than 30
#'   observed categories are not allowed because estimated probabilities would be
#'   unreliable.
#' @param covariates Optional character vector with the names of variables in
#'   \code{data} used to predict latent class membership. Internally, an intercept
#'   is always included. Character covariates are converted to factors and factors
#'   are dummy-coded using \code{model.matrix()}. Observations with missing values
#'   in the covariates are removed before estimation for ordinary latent class
#'   models. In temporal models, only the covariates at the first observation of
#'   each trajectory are used. These values must be observed.
#' @param outcomes Optional distal outcomes. It can be either a character vector
#'   with variable names in \code{data}, or a named list specifying the likelihood
#'   for each outcome. If a character vector is supplied, numeric variables are
#'   treated as Gaussian outcomes and non-numeric variables as multinomial
#'   outcomes. If a list is supplied, supported names are \code{gaussian} and
#'   \code{multinomial}. For example, \code{outcomes = c("y1", "y2", "z")}
#'   automatically assigns numeric outcomes to the Gaussian likelihood and
#'   non-numeric outcomes to the multinomial likelihood;
#'   \code{outcomes = list(gaussian = c("y1", "y2"))} adds Gaussian distal
#'   outcomes; and \code{outcomes = list(multinomial = "z")} adds a multinomial
#'   distal outcome. It is possible to predict different types of outcomes at a
#'   time using \code{outcomes = list(gaussian = c("y1", "y2"), multinomial = "z")}
#' @param penalties Logical value or named list controlling regularization. If
#'   \code{FALSE}, no penalties are used. If \code{TRUE}, default penalties are
#'   used. If a named list is supplied, missing penalty blocks are filled with
#'   their defaults. Valid penalty blocks are \code{beta}, \code{class},
#'   \code{prob}, \code{var}, and \code{Sigma}. The default is
#'   \code{list(beta = list(alpha = 0), class = list(alpha = 1),
#'   prob = list(alpha = 1), var = list(alpha = 1),
#'   Sigma = list(alpha = 1))}. The \code{beta} block may also contain
#'   \code{lambda} and \code{power} for ridge-type regularization.
#' @param model Optional model specification. This can be a named list used to
#'   fix parameters, impose equality constraints, or provide custom parameter
#'   labels. Names should match internal parameter blocks, for example
#'   \code{beta}, Gaussian or multinomial item names, or
#'   \code{Sigma|Class<i>} for multivariate
#'   Gaussian blocks. Character strings containing residual-dependency syntax
#'   such as \code{"y1 ~~ y2"} or \code{"u1 ~~ u2 ~~ u3"} are also used to
#'   identify residual covariances or residual associations. If an object of
#'   class \code{"llca"} is supplied, its model parameters are reused while the
#'   class-membership regression coefficients are re-estimated. If the supplied
#'   object also inherits from \code{"multistage"}, previous \code{"llca"}
#'   objects stored in its \code{extra} slot are traversed recursively so that
#'   parameters fixed in earlier stages are retained.
#' @param weights Optional numeric vector of observation weights, with one value
#'   per row of \code{data}. In temporal models, supply one positive weight per
#'   trajectory, in order of first appearance of the IDs in the input data.
#' @param start Optional named list of starting values. Names should correspond
#'   to parameter blocks in the model. Supplied values replace the corresponding
#'   default initial values, allowing partial specification of starting values.
#'   Use \code{start$transition} for a positive transition matrix whose columns
#'   sum to one, or \code{start$logtransition} for its reference logits.
#'   With a transition regression containing an intercept, these initialize the
#'   intercepts. Use \code{start$transition_beta} to specify slopes as well.
#' @param adjustment Character string selecting the estimation strategy when
#'   \code{covariates} are supplied. Use \code{"none"} for one-step estimation,
#'   \code{"bk"} for the Bakk--Kuha two-step method, or \code{"ml"} for the
#'   ML three-step correction based on classification error. Defaults to
#'   \code{"bk"} for ordinary latent class models. Temporal models use
#'   one-step estimation (\code{"none"}).
#' @param classification Character string used when \code{adjustment = "ml"}.
#'   Use \code{"modal"} for modal assignment or \code{"prop"} for proportional
#'   assignment when estimating the classification-error matrix.
#' @param control Optional list of optimization and estimation controls.
#'   Common entries include \code{rstarts} for the number of random starts,
#'   \code{cores} for parallel computation, \code{maxit} for the maximum number
#'   of optimizer iterations, and \code{opt} for the optimization algorithm.
#'   Available optimization methods include \code{"grad"}, \code{"lbfgs"},
#'   \code{"newton"}, and \code{"em"}. Convergence controls include
#'   \code{eps}, \code{df_eps}, and \code{step_eps}.
#'   When \code{opt = "em"}, \code{maxit} controls the maximum number of outer
#'   EM iterations. The numerical optimizer used in the M step is selected with
#'   \code{mopt}; available options are \code{"grad"}, \code{"lbfgs"}, and
#'   \code{"newton"}. \code{mstep_maxit} controls the maximum number of
#'   iterations within each M step and \code{mstep_eps} its convergence
#'   tolerance. Missing entries are replaced by internal defaults.
#' @param do.fit Logical. If \code{TRUE}, the model is estimated. If
#'   \code{FALSE}, the function returns an object containing the
#'   processed data, model structure, and optimization setup, but without running
#'   the optimizer.
#' @param verbose Logical. If \code{TRUE}, progress information is printed,
#'   especially when fitting several values of \code{nclasses}.
#' @param time Optional name of the time variable. Observations are sorted by
#'   time within each trajectory. Times must be unique within a trajectory.
#'   If omitted, or if every trajectory has a single observation, an ordinary
#'   latent class model is estimated.
#' @param id Optional name of the trajectory variable. When \code{time} is
#'   supplied and \code{id = NULL}, all observations form one trajectory.
#' @param transition Optional one-sided formula for HMM transition probabilities,
#'   for example \code{~ age11}. Each origin state has a multinomial logistic
#'   regression for the destination state, with Class1 as the reference.
#'   Predictors for the move from one visit to the next are taken from the
#'   departing visit, as in \pkg{depmixS4}. \code{NULL} and \code{~ 1} use a
#'   common transition matrix.
#' @param se Logical. If \code{TRUE}, store the parameter covariance matrix
#'   and standard errors in \code{@uncertainty}. Both adjustments propagate
#'   uncertainty from the measurement model. The ML adjustment also accounts
#'   for estimating the classification-error matrix on the same observations.
#'
#'
#' @details
#' The measurement model is defined by the variables supplied through
#' \code{gaussian} and \code{multinomial}. Variables not listed there are ignored
#' by the measurement model unless they are used as covariates or distal
#' outcomes.
#'
#' For Gaussian indicators, the model estimates class-specific means and
#' variances. Variances are parameterized through log-variances and transformed
#' to the positive scale during optimization.
#'
#' For multinomial indicators, the model estimates class-specific category
#' probabilities through a softmax parameterization. Each item is stored in one
#' matrix: the first rows contain probabilities and the following rows contain
#' their log parameters. The first log parameter is fixed to zero for
#' identification.
#'
#' When \code{covariates} are supplied and \code{adjustment = "none"}, class
#' probabilities are modeled in one step through multinomial-log coefficients
#' stored in the \code{beta} parameter block. The original Class1 is the reference
#' class, so its coefficients are fixed to zero. The fitted object retains
#' its native class order. Use \code{latInspect(fit, sort = TRUE)} for sorted
#' output without changing the reference class or the fitted object.
#'
#' When \code{adjustment = "bk"}, the measurement model is first estimated
#' without covariates. The structural model is then estimated with the
#' measurement parameters fixed. When \code{adjustment = "ml"}, the measurement
#' model is first estimated, cases are assigned to classes using either modal or
#' proportional classification, and the structural model is estimated using a
#' classification-error correction. With proportional assignment, the
#' standard errors account for the fitted posteriors in both the correction
#' and each person's structural likelihood weights. With modal assignment,
#' derivatives hold the winning class of each observed response pattern fixed.
#' This gives the local derivative for discrete indicators with unique winners
#' and an approximation for continuous or mixed indicators, or ties.
#' Both inference types use the same person-level sandwich for this adjustment.
#' Penalized fits use the penalized curvature and hold the penalty calibration
#' values fixed when computing standard errors.
#' A fitted model supplied through \code{model} provides measurement parameters.
#' Propagating their uncertainty requires matching participants and frequency
#' weights across measurement fits. Fixed classification logits require
#' positive probabilities in every cell of the correction matrix.
#'
#' For ordinary latent class models, the function compresses the data into
#' unique response/covariate patterns and
#' uses their frequencies as pattern weights. If observation weights are supplied
#' through \code{weights}, they are incorporated into the pattern weights.
#'
#' Temporal models retain all observations. Each adjacent pair of observations
#' within a trajectory represents one transition, irrespective of the elapsed
#' time. In \code{transition}, columns correspond to the previous state and rows
#' to the next state. Use \code{model$logtransition} to constrain the transition
#' logits for a common matrix. With transition predictors,
#' \code{model$transition_beta} and \code{start$transition_beta} specify
#' coefficients indexed by destination state, origin state and design-matrix column.
#' Standard R formula coding is used for factors and interactions. The first
#' destination's coefficients are zero by default. Outcomes contribute at
#' their observed times, conditional on the current state.
#'
#' Residual dependencies can be requested with covariance-style syntax in
#' \code{model}. For Gaussian indicators, terms such as \code{"y1 ~~ y2"}
#' define class-specific residual covariance parameters. For multinomial
#' indicators, dependency syntax defines joint categorical response blocks. For
#' example, \code{"u1 ~~ u2"} replaces the locally independent likelihood
#' contribution of \code{u1} and \code{u2} by a joint multinomial contribution
#' for \code{u1.u2}. Similarly, a connected dependency such as
#' \code{"u1 ~~ u2 ~~ u3"} defines one joint variable \code{u1.u2.u3}. Pairwise
#' interaction parameters are used to build the joint log-probabilities, and the
#' marginal item probabilities are recovered from the joint probabilities by
#' summing over the relevant joint levels. A partially observed block contributes
#' the sum of the joint probabilities consistent with its observed responses.
#'
#' When \code{control$opt = "em"}, posterior class-membership probabilities are
#' updated in the E step. For temporal models, the forward-backward recursion
#' also gives posterior probabilities for transitions between adjacent states.
#' These probabilities are held fixed while the expected complete-data
#' objective is numerically minimized in the M step. The M step can use gradient
#' descent, L-BFGS, or the Newton trust-region optimizer. After convergence,
#' model fit and post-estimation derivatives are evaluated using the observed-data
#' likelihood.
#'
#' @section Model and likelihood:
#' In an ordinary latent class model, let \eqn{\pi_{ik}} be the prior
#' probability of class \eqn{k} for case \eqn{i}, and let \eqn{b_{ik}}
#' be the density or probability of the observed responses in that class.
#' The observed-data log likelihood with frequency weights \eqn{w_i} is
#' \deqn{\ell = \sum_i w_i \log \left(\sum_k \pi_{ik} b_{ik}\right).}{
#' logLik = sum_i w[i] log(sum_k prior[i,k] * response[i,k]).}
#' Under local independence, \eqn{b_{ik}} is the product of the
#' class-specific item contributions. A residual-dependence block contributes
#' its joint probability or density. For a Gaussian indicator the term is
#' the normal density with the mean and variance of class \eqn{k}. For a
#' categorical indicator with observed category \eqn{r}, it is the fitted
#' probability of that category in class \eqn{k}. The posterior probability of class
#' \eqn{k} is \eqn{\pi_{ik}b_{ik}/\sum_h\pi_{ih}b_{ih}}.
#' With class-membership predictors \eqn{x_i} (including an intercept),
#' \eqn{\pi_{ik}} is proportional to \eqn{\exp(x_i^\top\beta_k)}, with
#' \eqn{\beta_1=0} for the reference class.
#'
#' For a hidden Markov model, \eqn{\pi} is the distribution at the first
#' visit. For a move from visit \eqn{t} to \eqn{t+1}, write
#' \eqn{T_t(k,j)=P(Z_{t+1}=k\mid Z_t=j,x_t)}. Transition regression uses
#' \eqn{T_t(k,j)\propto\exp(x_t^\top\gamma_{jk})}, normalized over
#' destinations \eqn{k} separately for each origin \eqn{j}.
#' Let \eqn{b_t} contain the emission probabilities or densities for one
#' visit and let \eqn{a_t} be the joint likelihood of the observations through
#' that visit and each current state. The forward recursion is
#' \deqn{a_1=\mathrm{diag}(b_1)\pi,\qquad
#' a_{t+1}=\mathrm{diag}(b_{t+1})T_t a_t.}{
#' a[1] = diag(b[1]) prior; a[t+1] = diag(b[t+1]) T[t] a[t].}
#' Summing the last vector gives one trajectory's likelihood. The model
#' adds its log likelihood once per trajectory, using its trajectory weight.
#' The implementation rescales the recursion at each visit for stability.
#'
#' @return
#' For a single directly fitted model, an S4 object
#' of class \code{"llca"} with the following slots for both latent class and
#' hidden Markov models:
#' \describe{
#'   \item{\code{version}}{Version of the \pkg{latent} package used to fit the model.}
#'   \item{\code{call}}{The matched function call.}
#'   \item{\code{timing}}{Elapsed optimization time. Empty when \code{do.fit = FALSE}.}
#'   \item{\code{dataList}}{Processed data objects, including measurement data,
#'   covariate design matrix, unique response patterns, pattern weights, and
#'   mappings between original rows and unique patterns.}
#'   \item{\code{modelInfo}}{Internal model structure used by the optimizer,
#'   including parameter labels, transformed-parameter labels, degrees of
#'   freedom, manifolds, transformations, estimators, and optimizer controls.}
#'   \item{\code{Optim}}{Raw output from the optimizer. Empty when
#'   \code{do.fit = FALSE}.}
#'   \item{\code{parameters}}{Estimated model parameters on the estimation scale,
#'   organized by parameter block. Empty when \code{do.fit = FALSE}.}
#'   \item{\code{transformed_pars}}{Estimated parameters after applying model
#'   transformations, including class probabilities, item probabilities,
#'   variances, standard deviations, joint probabilities, and log-likelihood
#'   components. Empty when \code{do.fit = FALSE}.}
#'   \item{\code{uncertainty}}{Parameter covariance, standard errors and
#'   the matrices used for inference, when requested.}
#'   \item{\code{extra}}{Additional information reserved for downstream methods.}
#' }
#'
#' When a structural model is fitted in stages, the function returns
#' an S4 object of class \code{"multistage_llca"}, which inherits from both
#' \code{"multistage"} and \code{"llca"}. The final-stage model is stored in the
#' ordinary slots and the fitted model from the preceding stage is stored in the
#' \code{extra} slot. This allows uncertainty from earlier estimation stages to
#' be propagated recursively by the multistage covariance methods.
#'
#' If \code{nclasses} contains several values, a list of fitted objects is
#' returned with class \code{"llcalist"}.
#'
#' @examples
#' set.seed(17)
#' items <- c("PURPOSE", "ACCURACY", "UNDERSTA", "COOPERAT")
#' control <- list(rstarts = 1L, cores = 1L)
#' fit <- lca(gss82, nclasses = 2L, multinomial = items, control = control)
#' getfit(fit)[c("loglik", "BIC")]
#' head(latInspect(fit, "posterior", sort = FALSE))
#'
#' # Relate class membership to a predictor using a two- or three-step fit.
#' bk <- lca(gss82, 2L, multinomial = items, covariates = "SEX",
#'           adjustment = "bk", control = control)
#' ml <- lca(gss82, 2L, multinomial = items, covariates = "SEX",
#'           adjustment = "ml", classification = "prop", control = control)
#' latInspect(bk, "coefs", sort = FALSE)
#' latInspect(ml, "classification_error", sort = FALSE)
#'
#' # One transition per pair of successive visits within a subject.
#' set.seed(17)
#' hmm <- lca(datasets::Indometh, nclasses = 2L, gaussian = "conc",
#'            id = "Subject", time = "time", transition = ~ time,
#'            control = list(opt = "em", mopt = "lbfgs", rstarts = 1L, cores = 1L))
#' latInspect(hmm, "transition", newdata = data.frame(time = 2), sort = FALSE)
#' head(latInspect(hmm, "smoothed", sort = FALSE)[["1"]])
#'
#' @export
lca <- function(data,
                nclasses = 1L,
                gaussian = NULL,
                multinomial = NULL,
                covariates = NULL,
                outcomes = NULL,
                model = NULL,
                weights = NULL,
                adjustment = "bk",
                classification = "modal",
                penalties = TRUE,
                start = NULL,
                control = NULL,
                do.fit = TRUE,
                verbose = TRUE,
                time = NULL,
                id = NULL,
                se = FALSE,
                transition = NULL) {

  #### Check input arguments ####

  # Check that data is a data.frame:
  if(!is.data.frame(data)) {
    stop("data must be a data.frame")
  }
  if(!is.logical(se) || length(se) != 1L || is.na(se)) {
    stop("se must be TRUE or FALSE.")
  }

  temporal <- FALSE
  if(!is.null(time)) {
    if(!nrow(data)) stop("Temporal data must contain at least one observation.")
    if(!is.character(time) || length(time) != 1L || !time %in% names(data) ||
       (!is.null(id) && (!is.character(id) || length(id) != 1L ||
                        !id %in% names(data)))) {
      stop("time and id must name columns of data; id may be NULL.")
    }
    ids <- if(is.null(id)) rep.int(1L, nrow(data)) else data[[id]]
    if(anyNA(ids) || anyNA(data[[time]])) stop("id and time cannot be missing.")
    trajectory <- match(ids, unique(ids))
    lengths <- tabulate(trajectory)
    temporal <- any(lengths > 1L)
  }
  if(!is.null(transition)) {
    if(!inherits(transition, "formula") || length(transition) != 2L) {
      stop("transition must be a one-sided formula, for example ~ age11.")
    }
    if(!temporal) stop("A transition formula requires repeated observations and a time variable.")
  }
  if(temporal) {
    if(missing(adjustment)) adjustment <- "none"
    if(tolower(adjustment) != "none") {
      stop("Temporal models currently require adjustment = 'none'.")
    }
    if(!is.null(model) && !is.list(model)) {
      stop("For temporal models, model must be a parameter specification list.")
    }
  }

  # Check weights if available:
  if(!is.null(weights)) {
    if(!is.numeric(weights) || any(!is.finite(weights) | weights <= 0)) {
      stop("weights must be a positive numeric vector.")
    }
    if(temporal && length(weights) != length(lengths)) {
      stop("weights must contain one value per trajectory.")
    }
    if(!temporal && length(weights) != nrow(data)) {
      stop("weights must be the same length than the number of rows in data.")
    }
  }

  # Check that nclasses is a (vector of) positive integer(s):
  if(!is.numeric(nclasses) || !length(nclasses) ||
     any(!is.finite(nclasses) | nclasses < 1L | nclasses != floor(nclasses))) {
    stop("nclasses must be a (vector of) positive integer(s)")
  }

  # Reject empty measurement models:
  if(length(c(gaussian, multinomial, unlist(outcomes))) == 0L) {
    stop("At least one indicator or outcome variable must be supplied.")
  }

  # Check that the named indicators, covariates, and outcomes exist in data:
  # Indicators:
  indicators <- c(multinomial, gaussian)
  missing_indicators <- setdiff(indicators, colnames(data))
  if(length(missing_indicators) > 0) {
    stop(
      "The following indicators are missing in `data`: ",
      paste(missing_indicators, collapse = ", ")
    )
  }


  # Covariates:
  if(!is.null(covariates) && !is.character(covariates)) {
    stop("covariates must be NULL or a character vector with variable names in data.")
  }
  missing_covariates <- setdiff(covariates, colnames(data))
  if(length(missing_covariates) > 0) {
    stop(
      "The following covariates are missing in `data`: ",
      paste(missing_covariates, collapse = ", ")
    )
  }

  # Outcomes:
  missing_outcomes <- setdiff(unlist(outcomes), colnames(data))
  if(length(missing_outcomes) > 0) {
    stop(
      "The following outcomes are missing in `data`: ",
      paste(missing_outcomes, collapse = ", ")
    )
  }

  there_are_covariates <- length(covariates) > 0L
  there_are_outcomes <- length(unlist(outcomes)) > 0L
  structural <- there_are_covariates || there_are_outcomes

  # Check overlapping variable roles

  outcome_names <- if(is.null(outcomes)) {
    character(0L)
  } else if(is.character(outcomes)) {
    outcomes
  } else {
    unlist(outcomes, use.names = FALSE)
  }

  all_roles <- c(gaussian, multinomial, covariates, outcome_names)
  all_roles <- all_roles[!is.na(all_roles)]

  duplicated_roles <- unique(all_roles[duplicated(all_roles)])

  if(length(duplicated_roles) > 0L) {
    stop(
      "Duplicated variable(s) found as indicator, covariate, or outcome: ",
      paste(duplicated_roles, collapse = ", ")
    )
  }

  # Check that control is either NULL or a list:
  if(is.null(control)) {
    control <- list()
  } else if(!is.list(control)) {
    stop("control must be NULL or a list.")
  }

  #### Class enumeration: run a model for different number of classes ####

  # Return a list of llca models:

  if(length(nclasses) > 1L) {

    result <- vector("list", length = length(nclasses))
    for(i in 1:length(nclasses)) {

      if(verbose) print(paste0("Model nclasses=", nclasses[i]))

      result[[i]] <- lca(data, nclasses = nclasses[i],
                         gaussian = gaussian, multinomial = multinomial,
                         covariates = covariates, outcomes = outcomes,
                         model = model, weights = weights,
                         adjustment = adjustment, classification = classification,
                         penalties = penalties, start = start,
                         control = control, do.fit = do.fit, verbose = verbose,
                         time = time, id = id, se = se, transition = transition)

      names(result)[i] <- paste("nclasses=", nclasses[i], sep = "")

    }

    class(result) <- "llcalist"

    return(result)

  }

  #### Adjustment methods to fit models with covariates and distal outcomes ####

  adjustment <- tolower(adjustment) # lowercase

  # Return a list of lcca models:

  if(structural && adjustment != "none") {

    if(adjustment == "bk") { # Bakk and Kuha adjustment

      result <- lca_bakk_kuha(data = data,
                              nclasses = nclasses,
                              gaussian = gaussian,
                              multinomial = multinomial,
                              covariates = covariates,
                              outcomes = outcomes,
                              penalties = penalties,
                              model = model,
                              weights = weights,
                              start = start,
                              control = control,
                              do.fit = do.fit,
                              verbose = verbose,
                              se = se)

    } else if(adjustment == "ml") { # ML LatentGold adjustment

      result <- lca_ml(data = data,
                       nclasses = nclasses,
                       gaussian = gaussian,
                       multinomial = multinomial,
                       covariates = covariates,
                       outcomes = outcomes,
                       penalties = penalties,
                       model = model,
                       weights = weights,
                       start = start,
                       control = control,
                       do.fit = do.fit,
                       verbose = verbose,
                       classification = classification,
                       se = se)

    } else {
      stop("Unknown adjustment method")
    }

    #### Result ####

    return(result)

  }

  # If no structural part or adjustment method is used, then proceed...

  #### Store original call ####

  mc <- match.call(expand.dots = TRUE)
  if(is.function(mc[[1L]])) mc[[1L]] <- quote(lca)
  if(!temporal) args <- mget(names(mc)[-1L], envir = environment(), inherits = FALSE)

  #### Create the dataList ####

  if(temporal) {
    ordering <- order(trajectory, data[[time]])
    data <- data[ordering, , drop = FALSE]
    if(anyDuplicated(data.frame(id = trajectory[ordering], time = data[[time]]))) {
      stop("Time values must be unique within each trajectory.")
    }
    first <- c(1L, head(cumsum(lengths), -1L) + 1L)
    initial_data <- data[first, , drop = FALSE]
    if(anyNA(initial_data[, covariates, drop = FALSE])) {
      stop("Initial-state covariates cannot be missing at trajectory starts.")
    }
  }

  dataList <- create_lca_dataList(data = data,
                                  nclasses = nclasses,
                                  covariates = if(!temporal) covariates,
                                  outcomes = outcomes,
                                  gaussian = gaussian,
                                  multinomial = multinomial,
                                  model = model,
                                  weights = if(!temporal) weights,
                                  collapse = !temporal)
  if(temporal) {
    # Covariates predict the initial state of each trajectory.
    design <- make_design_matrix(covariates, initial_data)
    trajectory_ids <- ids[ordering[first]]
    rownames(design) <- as.character(trajectory_ids)
    dataList$design <- dataList$cov_patterns <- design
    dataList$pdesign <- ncol(design)
    dataList$covariates_names <- covariates
    dataList$variables <- c(dataList$variables, covariates)
    dataList$lengths <- lengths
    dataList$trajectory_weights <- if(is.null(weights)) rep(1, length(lengths)) else weights
    dataList$initial_rows <- first
    dataList$trajectory_ids <- trajectory_ids
    dataList$ordering <- ordering
    dataList$inverse_ordering <- order(ordering)
    dataList$time <- time
    dataList$id <- id
    if(!is.null(transition)) {
      dataList <- .hmm_transition_setup(dataList, transition)
    }
    dataList$npossible_patterns <- NA_real_
  } else {
    dataList$args <- args
  }

  #### Check control parameters ####

  if(temporal && !is.null(start[["transition"]])) {
    A <- start[["transition"]]
    if(!is.null(start$logtransition)) {
      stop("Supply start$transition or start$logtransition, not both.")
    }
    if(!is.matrix(A) || !is.numeric(A) || !all(dim(A) == c(nclasses, nclasses)) ||
       any(!is.finite(A) | A <= 0) || any(abs(colSums(A) - 1) > 1e-8)) {
      stop("start$transition must be a positive column-stochastic matrix.")
    }
    states <- dataList$class_names
    template <- matrix(NA_real_, nclasses, nclasses, dimnames = list(states, states))
    A <- insert_partial_object(template, A, object_name = "transition")
    start$logtransition <- sweep(log(A), 2L, log(A[1L, ]), "-")
    start$transition <- NULL
  }
  if(!is.null(dataList$transition_design) && !is.null(start[["logtransition"]])) {
    A <- start[["logtransition"]]
    states <- dataList$class_names
    if(!is.null(start$transition_beta) ||
       !"(Intercept)" %in% colnames(dataList$transition_design)) {
      stop("Specify start$transition_beta for this transition regression.")
    }
    if(!is.matrix(A) || !is.numeric(A) || !all(dim(A) == nclasses) || any(!is.finite(A))) {
      stop("start$logtransition must be a finite matrix with one row and column per state.")
    }
    axes <- if(is.null(dimnames(A))) list(states, states) else dimnames(A)
    start$transition_beta <- array(A, c(nclasses, nclasses, 1L),
                                   dimnames = c(axes, list("(Intercept)")))
    start$logtransition <- NULL
  }

  # Update and check control parameters:
  control$penalties <- penalties # Either a logical or a list of named penalties
  control$start <- start # Optional named list with initial values
  control <- lca_control(control, temporal) # Check the control inputs and create defaults

  #### Create the model ####

  # Fix the measurement part of the model if a previous llca fit was provided in
  # the model argument. This is usually done for two or three-step estimation:

  # control$model <- model

  if(!is.null(model) && !inherits(model, "llca") && !is.list(model)) {
    stop("model must be a llca object or a list containing parameter blocks or llca objects")
  }

  # Get the model specification:
  full_model <- create_lca_model(dataList = dataList,
                                 nclasses = nclasses,
                                 model = model,
                                 control = control)
  list2env(full_model, envir = environment())

  #### Object class ####

  object_class <- if(length(previous_models) > 0L) {
    "multistage_llca"
  } else {
    "llca"
  }

  #### Create the manifold, transformation, and estimator structures ####

  # Generate the structures for optimization:
  modelInfo <- create_lca_modelInfo(dataList = dataList,
                                    full_model = full_model,
                                    control = control)

  #### Fit the model ####

  if(!do.fit) { # Just get the model specification (empty model)

    result <- new(object_class,
                  version            = as.character(packageVersion("latent")),
                  call               = mc,
                  timing             = numeric(),
                  dataList           = dataList,
                  modelInfo          = modelInfo,
                  Optim              = list(),
                  parameters         = list(),
                  transformed_pars   = list(),
                  extra              = previous_models)

    #### Result ####

    return(result)

  }

  modelInfo$control_optimizer$cores <- min(modelInfo$control_optimizer$rstarts,
                                           modelInfo$control_optimizer$cores)
  # Perform the optimization (fit the model):
  Optim <- optimizer(control_manifold = modelInfo$control_manifold,
                     control_transform = modelInfo$control_transform,
                     control_estimator = modelInfo$control_estimator,
                     control_optimizer = modelInfo$control_optimizer)

  # Collect all the information about the optimization:

  names(Optim$parameters) <- modelInfo$parameters_labels
  names(Optim$transparameters) <- modelInfo$transparameters_labels
  names(Optim$g) <- modelInfo$parameters_labels
  names(Optim$rg) <- modelInfo$parameters_labels
  names(Optim$dir) <- modelInfo$parameters_labels

  # Use the observed likelihood for post-estimation derivatives:
  modelInfo$control_estimator[[1]]$estimator <- if(temporal) "lhmm" else "lca"

  #### Process the outputs ####

  # Create the transformed parameters:
  transformed_pars <- fill_in(modelInfo$trans,
                              Optim$transparameters)

  parameters <- transformed_pars[names(modelInfo$param)]

  #### latent object ####

  elapsed <- Optim$elapsed

  result <- new(object_class,
                version            = as.character(packageVersion("latent")),
                call               = mc,
                timing             = elapsed,
                dataList           = dataList,
                modelInfo          = modelInfo,
                Optim              = Optim,
                parameters         = parameters,
                transformed_pars   = transformed_pars,
                extra              = previous_models)
  if(se) result <- .fit_with_uncertainty(result)

  #### Result ####

  return(result)

}
