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

#### Function to create the dataList ####

create_lca_dataList <- function(data = NULL,
                                nclasses = NULL,
                                covariates = NULL,
                                outcomes = NULL,
                                gaussian = NULL,
                                multinomial = NULL,
                                model = NULL,
                                weights = NULL,
                                collapse = TRUE) {

  #### Out covariates, indicators, and outcomes names ####

  indicators_names <- intersect(c(multinomial, gaussian), colnames(data))
  covariates_names <- intersect(covariates, colnames(data))
  outcomes_names <- intersect(unlist(outcomes), colnames(data))
  variables <- c(indicators_names, covariates_names, outcomes_names)

  # Check for all missing variables:
  all_missing <- vapply(
    data[, variables, drop = FALSE],
    FUN = function(x) all(is.na(x)),
    FUN.VALUE = logical(1L)
  )
  if(any(all_missing)) {
    stop(
      "The following variable(s) have only missing values: ",
      paste(names(all_missing)[all_missing], collapse = ", ")
    )
  }

  #### Add each outcome to a likelihood model ####

  if(is.list(outcomes)) {
    if(is.null(names(outcomes)) || any(names(outcomes) == "")) {
      stop("All elements in outcomes must be named.")
    }
    # Check for unknown likelihoods:
    unknown <- setdiff(names(outcomes), c("gaussian", "multinomial"))
    if(length(unknown) > 0L) {
      stop(
        "Unknown outcome likelihood(s): ",
        paste(unknown, collapse = ", ")
      )
    }
  }

  # If outcomes is a character vector, transform it into a named likelihood list
  if(is.character(outcomes)) {

    out <- data[, outcomes, drop = FALSE]
    numeric_vars <- vapply(out, is.numeric, logical(1))
    outcomes <- list(
      gaussian = outcomes[numeric_vars],
      multinomial = outcomes[!numeric_vars]
    )

  }

  # Now outcomes is either NULL or a named list of likelihoods
  if(is.null(outcomes)) {
    outcomes$any_outcomes <- FALSE
    outcomes$outcomes_names <- NULL
  } else {
    outcomes$any_outcomes <- TRUE
    if(!is.null(outcomes$multinomial)) {
      multinomial <- c(multinomial, outcomes$multinomial)
      outcomes$outcomes_names <- c(outcomes$outcomes_names, outcomes$multinomial)
    }
    if(!is.null(outcomes$gaussian)) {
      gaussian <- c(gaussian, outcomes$gaussian)
      outcomes$outcomes_names <- c(outcomes$outcomes_names, outcomes$gaussian)
    }

    outcomes$outcomes_names <- intersect(outcomes$outcomes_names, colnames(data))

  }

  #### Create the design matrix from the covariates ####

  # Remove participants with missing data in any covariate:
  if(length(covariates_names) > 0L) {
    remove <- which(!complete.cases(data[, covariates_names, drop = FALSE]))
  } else {
    remove <- integer(0L)
  }

  if(length(remove) > 0L) {

    missing <- colSums(is.na(data[, covariates_names, drop = FALSE]))
    missing <- missing[missing > 0L]

    warning(
      "Missing data detected in covariates:\n",
      paste0(
        names(missing), ": ",
        missing,
        " missing observation",
        ifelse(missing == 1L, "", "s"),
        collapse = "\n"
      ),
      "\nIn total, ",
      length(remove),
      " observation",
      if(length(remove) == 1L) " was" else "s were",
      " removed."
    )

    data <- data[-remove, , drop = FALSE]

    if(!is.null(weights)) {
      weights <- weights[-remove]
    }

  }

  # Create the matrix of predictors for latent class probabilities:
  # covariates must be a character vector with the name of the predictors in data:
  design <- make_design_matrix(covariates = covariates_names, data = data)
  pdesign <- ncol(design) # Number of columns of the design matrix

  if(nrow(data) == 0L) {
    stop("No observations remain after removing rows with missing covariates.")
  }

  # Check for all missing variables again:
  all_missing <- vapply(
    data[, variables, drop = FALSE],
    FUN = function(x) all(is.na(x)),
    FUN.VALUE = logical(1L)
  )
  if(any(all_missing)) {
    stop(
      "The following variable(s) have only missing values after removing rows
      with missing covariates: ",
      paste(names(all_missing)[all_missing], collapse = ", ")
    )
  }

  # Number of subjects after removing rows with missingness in the covariates:
  nobs <- nrow(data)

  #### Find the unique data patterns and compute the weights ####

  any_continuous <- FALSE # If any variable is continuous, don't find patterns
  if(length(gaussian) > 0L) any_continuous <- TRUE
  patterns <- make_patterns(data = data[, variables, drop = FALSE],
                            weights = weights,
                            any_continuous = any_continuous || !collapse)

  design_patterns <- design[patterns$full2short, , drop = FALSE]

  #### Process the indicators ####

  # If at least two items are gaussian, check which of them are involved in
  # covariance structures in the model argument so they are modeled with a
  # multivariate normal distribution. Create also a target matrix where TRUE
  # means that a given covariance is estimated and FALSE means that it is fixed
  # to zero. The diagonal of target should be FALSE because variances are
  # not estimated directly but parameterized as exp(log variances):
  dependencies <- parse_lca_dependencies(model = model,
                                         gaussian = gaussian,
                                         multinomial = multinomial)

  gaussian_objects <- check_mvgaussian(gaussian, dependencies)
  # check_mvgaussian outputs gaussian, mvgaussian, and target:
  list2env(gaussian_objects, envir = environment())

  multinomial <- objects_multinomial_lca(data, patterns, multinomial, nclasses, model)
  gaussian <- objects_gaussian_lca(data, patterns, gaussian, nclasses)
  mvgaussian <- objects_mvgaussian_lca(data, patterns, mvgaussian, nclasses,
                                       target)

  list2env(multinomial, envir = environment())
  list2env(gaussian, envir = environment())
  list2env(mvgaussian, envir = environment())

  # Select the subset of data with the variables that are used in the
  # measurement model (keeping the original ordering):
  model_labels <- rep(c("multinomial", "gaussian", "mvgaussian"),
                      times = c(nmultinomial, ngaussian, nmvgaussian))
  model_vector <- c(multinomial_names, gaussian_names, mvgaussian_names)
  idx <- match(colnames(data), model_vector); idx <- idx[!is.na(idx)]
  # match each item with its respective likelihood model:
  variable_type <- model_labels[idx]
  names(variable_type) <- model_vector[idx]

  #### Possible response patterns and degrees of freedom ####

  # Get the number of possible response patterns:
  if(all(variable_type == "multinomial")) { # If all the items are multinomial...

    # If all the items are multinomial, the number of possible patterns is:
    npossible_patterns <- min(prod(multinomial_factor_lengths)-1L, nobs)
    # From technical manual of LatentGOLD 6.1 (p.68)

  } else { # If any item is not multinomial...

    npossible_patterns <- nobs

  }

  #### Check for residual dependencies in multinomial items ####

  mvmultinomial <- check_mvmultinomial(multinomial, dependencies, patterns)

  #### Store objects in dataList ####

  dataList <- vector("list")
  dataList$data <- data
  dataList$nclasses <- nclasses
  dataList$design <- design
  dataList$variable_type <- variable_type
  dataList$nobs <- nobs
  dataList$cov_patterns <- design_patterns
  dataList$npatterns <- patterns$npatterns
  dataList$npossible_patterns <- npossible_patterns
  dataList$pattern_names <- patterns$pattern_names
  dataList$pdesign <- pdesign
  dataList$pattern_weights <- patterns$pattern_weights
  dataList$full2short <- patterns$full2short
  dataList$short2full <- patterns$short2full
  dataList$gaussian <- gaussian
  dataList$mvgaussian <- mvgaussian
  dataList$multinomial <- multinomial
  dataList$mvmultinomial <- mvmultinomial
  dataList$dependencies <- dependencies
  dataList$indicators_names <- indicators_names
  dataList$covariates_names <- covariates_names
  dataList$outcomes_names <- outcomes_names
  dataList$variables <- variables
  dataList$outcomes <- outcomes
  dataList$class_names <- paste("Class", 1:nclasses, sep = "")

  #### Return ####

  return(dataList)

}

#### Function to create the model structures ####

create_lca_model <- function(dataList, nclasses, model = NULL, control) {

  # Generate the model syntax and initial parameter values

  list2env(dataList, envir = environment())

  class_names <- dataList$class_names
  temporal <- !is.null(dataList$lengths)
  control$class_names <- class_names
  initial_names <- if(nrow(cov_patterns) == npatterns) pattern_names else rownames(cov_patterns)

  #### Separate llca objects from ordinary model specifications ####

  llca_models <- list()

  if(inherits(model, "llca")) {

    llca_models <- list(model)
    model <- NULL

  } else if(is.list(model)) {

    llca_obj <- which(vapply(model, inherits, logical(1L), what = "llca"))

    if(length(llca_obj) > 0L) {
      llca_models <- model[llca_obj]
      model <- model[-llca_obj]

      if(length(model) == 0L) {
        model <- NULL
      }
    }

  }

  #### Model for the transformed parameters ####

  if(temporal && length(llca_models) > 0L) {
    stop("Multistage fitting is not yet implemented for temporal models.")
  }
  if(!is.null(dataList$transition_design) &&
     (!is.null(model[["logtransition"]]) || !is.null(model[["transition"]]))) {
    stop("Use model$transition_beta to constrain transition regression coefficients.")
  }

  pred_names <- colnames(design) # Names of intercept + predictors

  list_struct <- vector("list")
  k <- 1L

  # Model for the betas:

  list_struct[[k]] <- list(name = "beta",
                           type = "matrix",
                           dim = c(pdesign, nclasses),
                           rownames = pred_names,
                           colnames = class_names)
  k <- k+1L

  list_struct[[k]] <- list(name = "theta",
                           type = "matrix",
                           dim = c(nrow(cov_patterns), nclasses),
                           rownames = initial_names,
                           colnames = class_names)
  k <- k+1L

  list_struct[[k]] <- list(name = "class",
                           type = "matrix",
                           dim = c(nrow(cov_patterns), nclasses),
                           rownames = initial_names,
                           colnames = class_names)
  k <- k+1L

  # list_struct[[k]] <- list(name = "loglik",
  #                          type = "array",
  #                          dim = c(npatterns, nitems, nclasses),
  #                          dimnames = list(pattern_names,
  #                                          item_names,
  #                                          class_names))

  list_struct[[k]] <- list(name = "loglik",
                           type = "matrix",
                           dim = c(npatterns, nclasses),
                           dimnames = list(pattern_names,
                                           class_names))
  k <- k+1L

  list_struct <- c(list_struct,
                   model_gaussian_lca(nclasses, dataList),
                   model_mvgaussian_lca(nclasses, dataList),
                   model_multinomial_lca(nclasses, dataList))

  if(temporal) {
    if(is.null(dataList$transition_design)) {
      for(nm in c("logtransition", "transition")) {
        list_struct[[length(list_struct) + 1L]] <- list(name = nm, type = "matrix",
          dim = c(nclasses, nclasses), rownames = class_names, colnames = class_names)
      }
    } else {
      X <- dataList$transition_design
      states <- list(next_state = class_names, previous_state = class_names)
      list_struct[[length(list_struct) + 1L]] <- list(name = "transition_beta", type = "array",
        dim = c(nclasses, nclasses, ncol(X)), dimnames = c(states, list(term = colnames(X))))
      for(nm in c("logtransition", "transition")) {
        list_struct[[length(list_struct) + 1L]] <- list(name = nm, type = "array",
          dim = c(nclasses, nclasses, nrow(X)), dimnames = c(states, list(pattern = rownames(X))))
      }
    }
  }

  # Create the full transparameter structure:
  trans <- create_parameters(list_struct)

  #### Model for the parameters ####

  param <- list()

  # Model for the betas:
  param <- constraints_beta_lca(dataList, param, trans)

  # Model for multinomial items:
  param <- constraints_multinomial_lca(dataList, param, trans)

  # Model for gaussian items:
  param <- constraints_gaussian_lca(dataList, param, trans)

  # Model for multivariate gaussian items:
  param <- constraints_mvgaussian_lca(dataList, param, trans)

  if(!is.null(trans$transition_beta)) {
    param$transition_beta <- trans$transition_beta
    param$transition_beta[1L, , ] <- "0"
  } else if(temporal) {
    param$logtransition <- trans$logtransition
    param$logtransition[1L, ] <- "0"
  }

  # Reorder the parameter list to match the ordering of the indicator variables:
  pos <- match(indicators_names, names(param))
  pos <- pos[!is.na(pos)]
  idx <- seq_along(param)
  idx[sort(pos)] <- pos
  param <- param[idx]

  #### Fixed parameters and equality constraints ####

  model_constraints <- apply_model_lca(model = model,
                                       llca_models = llca_models,
                                       param = param,
                                       trans = trans,
                                       control = control)

  param <- model_constraints$param
  trans <- model_constraints$trans

  #### Create the initial values for the parameters ####

  init_param <- .start_lca(param, dataList, control)

  #### Custom initial values ####

  init_param <- custom_init_param(control$start, init_param)

  #### Return ####

  result <- list(param = param,
                 trans = trans,
                 init_param = init_param,
                 previous_models = llca_models,
                 control = control)

  #### Result ####

  return(result)

}

#### Function to create the modelInfo ####

create_lca_modelInfo <- function(dataList, full_model, control) {

  # Generate control_manifold, control_transform, and control_estimator

  list2env(dataList, envir = environment())
  list2env(full_model, envir = environment())

  nclasses <- ncol(trans$class)
  temporal <- !is.null(dataList$lengths)

  #### Manifolds ####

  manifolds <- list(
    list(manifold = "euclidean", parameters = names(param))
  )

  control_manifold <- create_manifolds(manifolds = manifolds,
                                       structures = param)

  #### Transformations ####

  transforms <- list()
  k <- 1L

  # betas to thetas:
  transforms[[k]] <- list(transform = "column_space",
                          parameters_in = "beta",
                          parameters_out = "theta",
                          extra = list(X = cov_patterns))
  k <- k+1L

  # thetas to classes with softmax:
  for(s in seq_len(nrow(trans$class))) {

    transforms[[k]] <- list(transform = "softmax",
                            parameters_in = list(trans$theta[s, ]),
                            parameters_out = list(trans$class[s, ]))
    k <- k + 1L

  }

  # Conditional likelihoods:
  if(!is.null(trans$transition_beta)) {
    # column_space multiplies X by a coefficient matrix with one column per
    # destination/origin pair. Put the predictor and pattern axes first.
    transforms[[k]] <- list(transform = "column_space",
                            parameters_in = list(aperm(trans$transition_beta, c(3L, 1L, 2L))),
                            parameters_out = list(aperm(trans$logtransition, c(3L, 1L, 2L))),
                            extra = list(X = dataList$transition_design))
    k <- k + 1L
    for(s in seq_len(nrow(dataList$transition_design))) {
      for(j in seq_len(nclasses)) {
        transforms[[k]] <- list(transform = "softmax",
                                parameters_in = list(trans$logtransition[, j, s]),
                                parameters_out = list(trans$transition[, j, s]))
        k <- k + 1L
      }
    }
  } else if(temporal) {
    for(j in seq_len(nclasses)) {
      transforms[[k]] <- list(transform = "softmax",
                              parameters_in = list(trans$logtransition[, j]),
                              parameters_out = list(trans$transition[, j]))
      k <- k + 1L
    }
  }

  transforms <- c(transforms,
                  transformations_multinomial_lca(trans, dataList),
                  transformations_gaussian_lca(trans, dataList),
                  transformations_mvgaussian_lca(trans, dataList))

  control_transform <- create_transforms(transforms = transforms,
                                         structures = trans)

  #### Estimators ####

  estimators <- list()
  G <- 1L

  likelihood_parameters <- c("class", "loglik")
  likelihood_extra <- list(S = npatterns, I = nclasses,
                            weights = pattern_weights, double_names = "lca")
  if(temporal) {
    likelihood_parameters <- c(likelihood_parameters, "transition")
    likelihood_extra$lengths <- lengths
    likelihood_extra$weights <- trajectory_weights
    likelihood_extra$double_names <- "lhmm"
    if(!is.null(dataList$transition_index)) {
      likelihood_extra$transition_index <- dataList$transition_index - 1L
    }
  }

  estimators[[G]] <- list(estimator = control$estimator,
                          parameters = likelihood_parameters,
                          extra = likelihood_extra)
  G <- G + 1L

  # Choose whether using Bayes constants:
  if(control$reg) {

    # Bayes Constant for class probabilities:
    alpha <- control$penalties$class$alpha
    estimators_bayes1 <- bayes1(trans, nclasses, alpha, nobs, cov_patterns)

    # Bayes Constant for standard deviations:
    alpha <- control$penalties$var$alpha
    estimators_bayes3 <- bayes3(trans, gaussian, alpha, nclasses, nobs)

    # Bayes Constant for error covariance matrices:
    alpha <- control$penalties$Sigma$alpha
    estimators_bayes4 <- bayes4(trans, mvgaussian, alpha, nclasses, nobs)

    # Bayes Constant for multinomial probabilities:
    alpha <- control$penalties$prob$alpha
    estimators_bayes2 <- bayes2(trans, multinomial, nclasses, alpha, nobs)

    # Gaussian regularization for coefficients:
    alpha <- control$penalties$beta$alpha
    estimators_gaussloglik <- gaussloglik(trans, alpha, nobs, cov_patterns)

    # Ridge regularization for coefficients:
    lambda <- control$penalties$beta$lambda
    power <- control$penalties$beta$power
    estimators_ridge <- ridge(trans, lambda, power, nobs)

    # add the regularizations:
    estimators <- c(estimators,
                    estimators_bayes1, estimators_bayes2,
                    estimators_bayes3, estimators_bayes4,
                    estimators_gaussloglik, estimators_ridge)

  }

  control_estimator <- create_estimators(estimators = estimators,
                                         structures = trans)

  #### Pass the initial values to vectors ####

  inits <- create_init(trans, param, init_param,
                       control_transform = control_transform, control)
  list2env(inits, envir = environment())

  #### Set up the optimizer ####

  # Create defaults for the control of the optimizer:
  control_optimizer <- control
  control_optimizer$parameters <- parameters
  control_optimizer$transparameters <- transparameters
  control_optimizer$init_param <- init_param
  control_optimizer$transparam2param <- trans2param-1L

  #### Return ####

  modelInfo <- list(param = param,
                    trans = trans,
                    nparam = nparam,
                    ntrans = ntrans,
                    parameters_labels = parameters_labels,
                    transparameters_labels = transparameters_labels,
                    dof = npossible_patterns - nparam,
                    control_manifold = control_manifold,
                    control_transform = control_transform,
                    control_estimator = control_estimator,
                    control_optimizer = control_optimizer)

  return(modelInfo)

}

#### Function to create the control list of optimization parameters ####

lca_control <- function(control, temporal = FALSE) {

  # Auxiliary function for lca.R

  # Control input

  penalty_defaults <- list(
    # beta  = list(alpha = 0, lambda = 0, power = 0),
    beta  = list(alpha = 0),
    class = list(alpha = 1),
    prob  = list(alpha = 1),
    var   = list(alpha = 1),
    Sigma = list(alpha = 1)
  )

  if(isFALSE(control$penalties)) {

    control$reg <- FALSE

  } else if(isTRUE(control$penalties)) {

    control$reg <- TRUE
    control$penalties <- penalty_defaults

  } else if(is.list(control$penalties)) {

    control$reg <- TRUE

    # Check that all supplied penalty names are valid
    unknown_penalties <- setdiff(names(control$penalties), names(penalty_defaults))

    if(length(unknown_penalties) > 0L) {
      stop(
        "Unknown penalty name(s): ",
        paste(unknown_penalties, collapse = ", ")
      )
    }

    # Fill missing penalty objects, while keeping user-specified values
    control$penalties <- utils::modifyList(
      penalty_defaults,
      control$penalties
    )

  } else {

    stop("penalties should be TRUE, FALSE, or a named list")

  }

  if(is.null(control$free_beta)) {
    control$free_beta <- TRUE
  }

  if(is.null(control$step_maxit)) {
    control$step_maxit <- 30L
  } else if(control$step_maxit < 1L) {
    stop("step_maxit must be an integer greater than 0")
  }

  if(is.null(control$c1)) {
    control$c1 <- 0.5
  } else if(control$c1 < 0L) {
    stop("c1 must be a positive number, preferable lower than c2")
  }

  if(is.null(control$c2)) {
    control$c2 <- 0.5
  } else if(control$c2 < 0L) {
    stop("c2 must be a positive number, preferable larger than c1")
  }

  if(is.null(control$step_eps)) {
    control$step_eps <- 1e-09
  } else if(control$step_eps < 0) {
    stop("step_eps must be a positive number, preferable close to 0")
  }

  if(is.null(control$df_eps)) {
    control$df_eps <- 1e-09
  } else if(control$df_eps < 0) {
    stop("df_eps must be a positive number, preferable close to 0")
  }

  if(is.null(control$eps)) {
    control$eps <- 1e-05
  } else if(control$eps < 0) {
    stop("eps must be a positive number, preferable close to 0")
  }

  if(is.null(control$M)) {
    control$M <- 100L
  } else if(control$M < 0L) {
    stop("M must be a positive integer")
  }

  if(is.null(control$ss_fac)) {
    control$ss_fac <- 2
  } else if(control$ss_fac <= 1) {
    stop("ss_fac must be a positive integer larger than 1")
  }

  if(is.null(control$maxit)) {
    control$maxit <- 1000L
  } else if(control$maxit < 0L) {
    stop("maxit must be a positive integer")
  }

  if(is.null(control$cores)) {
    control$cores <- max(1L, parallel::detectCores()-1L)
  } else if(control$cores < 1L) {
    stop("cores must be a positive integer")
  }

  if(is.null(control$opt)) {
    control$opt <- "lbfgs"
  } else if(control$opt == "newton") {
    if(is.null(control$tcg_maxit)) {
      control$tcg_maxit <- 100L
    } else if(control$tcg_maxit < 0L) {
      stop("tcg_maxit must be a positive integer")
    }
  }

  if(is.null(control$rstarts)) {
    control$rstarts <- 16L
  } else if(control$rstarts < 1L ||
            !all(control$rstarts == as.integer(control$rstarts))) {
    stop("rstarts must be a positive integer")
  }

  if(control$opt == "em") {

    control$estimator <- if(temporal) "lhmmEM" else "lcaEM"

    if(is.null(control$mstep_maxit)) {
      control$mstep_maxit <- 30L
    } else if(control$mstep_maxit < 1L) {
      stop("mstep_maxit must be an integer greater than 0")
    }

    if(is.null(control$mstep_eps)) {
      control$mstep_eps <- 1e-05
    } else if(control$mstep_eps < 0) {
      stop("mstep_eps must be a positive number, preferable close to 0")
    }

    if(is.null(control$mopt)) {
      control$mopt <- "grad"
    }

  } else {
    control$estimator <- if(temporal) "lhmm" else "lca"
  }

  return(control)

}

#### Auxiliary functions for create_lca_dataList ####

make_design_matrix <- function(covariates, data, drop_levels = TRUE, contrasts = NULL) {

  nobs <- nrow(data)

  if(is.null(covariates) || length(covariates) == 0L) {

    X <- matrix(
      1,
      nrow = nobs,
      ncol = 1L,
      dimnames = list(NULL, "(Intercept)")
    )

  } else {

    if(!is.character(covariates)) {
      stop("covariates must be NULL or a character vector with variable names in data.")
    }

    X_df <- data[, covariates, drop = FALSE]

    # Transform characters into factors:
    char_cols <- vapply(X_df, is.character, logical(1L))
    X_df[char_cols] <- lapply(X_df[char_cols], factor)

    # Create design matrix:
    if(drop_levels) X_df <- droplevels(X_df)
    mf <- model.frame(~ . + 1, data = X_df, na.action = na.pass)
    X  <- model.matrix(~ . + 1, data = mf, contrasts.arg = contrasts)

    # Rename factor dummy columns:
    fac_cols <- names(X_df)[vapply(X_df, is.factor, logical(1L))]

    for(v in fac_cols) {

      term_id <- match(v, attr(terms(~ . + 1, data = X_df), "term.labels"))
      i <- which(attr(X, "assign") == term_id)

      if(length(i) > 0L) {
        old_names <- colnames(X)[i]
        level_names <- substring(old_names, nchar(v) + 1L)
        colnames(X)[i] <- paste0(v, "_", level_names)
      }
    }
  }

  return(X)

}

extract_cov_pairs <- function(model) {

  flatten_text <- function(x) {
    if(is.null(x)) {
      return(character(0))
    }

    if(is.list(x)) {
      return(unlist(lapply(x, flatten_text), use.names = FALSE))
    }

    out <- tryCatch(as.character(x), error = function(e) character(0))
    out[!is.na(out)]
  }

  txt <- flatten_text(model)

  if(length(txt) == 0L || !any(grepl("~~", txt, fixed = TRUE))) {
    return(NULL)
  }

  lines <- unlist(strsplit(txt, "\n", fixed = TRUE), use.names = FALSE)
  lines <- trimws(lines[grepl("~~", lines, fixed = TRUE)])

  if(length(lines) == 0L) {
    return(NULL)
  }

  pairs_list <- lapply(lines, function(line) {

    line <- sub("#.*$", "", line)
    line <- trimws(line)

    vars <- trimws(unlist(strsplit(line, "\\s*~~\\s*"), use.names = FALSE))
    vars <- vars[nzchar(vars)]

    if(length(vars) < 2L) {
      return(NULL)
    }

    out <- t(utils::combn(vars, 2))
    colnames(out) <- c("lhs", "rhs")
    out

  })

  pairs_list <- Filter(Negate(is.null), pairs_list)

  if(length(pairs_list) == 0L) {
    return(NULL)
  }

  pairs <- do.call(rbind, pairs_list)

  # Remove duplicated/reversed pairs:
  pairs <- t(apply(pairs, 1L, sort))
  colnames(pairs) <- c("lhs", "rhs")
  pairs <- unique(pairs)

  as.data.frame(pairs, stringsAsFactors = FALSE)

}

group_connected_pairs <- function(pairs) {

  if(!is.data.frame(pairs) || ncol(pairs) < 2L) {
    stop("`pairs` must be a data.frame with at least two columns.")
  }

  lhs <- as.character(pairs[[1L]])
  rhs <- as.character(pairs[[2L]])

  if(anyNA(lhs) || anyNA(rhs)) {
    stop("`pairs` cannot contain NA values.")
  }

  # Preserve order of first appearance
  elements <- unique(c(rbind(lhs, rhs)))

  # Create adjacency list
  adj <- setNames(vector("list", length(elements)), elements)

  for (i in seq_along(lhs)) {
    a <- lhs[i]
    b <- rhs[i]

    adj[[a]] <- unique(c(adj[[a]], b))
    adj[[b]] <- unique(c(adj[[b]], a))
  }

  visited <- setNames(rep(FALSE, length(elements)), elements)

  element_groups <- list()
  pair_groups <- list()

  for (el in elements) {

    if(visited[[el]]) next

    stack <- el
    group <- character()

    while (length(stack) > 0L) {

      current <- stack[[1L]]
      stack <- stack[-1L]

      if(visited[[current]]) next

      visited[[current]] <- TRUE
      group <- c(group, current)

      neighbours <- adj[[current]]
      neighbours <- neighbours[!visited[neighbours]]

      stack <- c(stack, neighbours)
    }

    # Pairs involved in this connected component
    pair_idx <- lhs %in% group & rhs %in% group

    element_groups[[length(element_groups) + 1L]] <- group
    pair_groups[[length(pair_groups) + 1L]] <- pairs[pair_idx, , drop = FALSE]
  }

  names(element_groups) <- paste0("group", seq_along(element_groups))
  names(pair_groups) <- paste0("group", seq_along(pair_groups))

  list(
    elements = element_groups,
    pairs = pair_groups
  )
}

parse_lca_dependencies <- function(model, gaussian = NULL, multinomial = NULL) {

  dependencies <- list(
    all_pairs = NULL,
    gaussian_pairs = NULL,
    multinomial_pairs = NULL,
    multinomial_groups = NULL
  )

  error_covs <- extract_cov_pairs(model)

  if(is.null(error_covs)) {
    return(dependencies)
  }

  error_covs$lhs <- as.character(error_covs$lhs)
  error_covs$rhs <- as.character(error_covs$rhs)

  dependencies$all_pairs <- error_covs

  #### Check unsupported dependency statements ####

  # Variables belonging to different likelihoods cannot be modeled jointly

  supported <- (
    error_covs$lhs %in% gaussian &
      error_covs$rhs %in% gaussian
  ) | (
    error_covs$lhs %in% multinomial &
      error_covs$rhs %in% multinomial
  )

  supported <- supported & error_covs$lhs != error_covs$rhs

  unsupported <- error_covs[!supported, , drop = FALSE]

  if(nrow(unsupported) > 0L) {

    unsupported_names <- paste(
      unsupported$lhs,
      unsupported$rhs,
      sep = " ~~ "
    )

    stop(
      "Unsupported residual dependency/dependencies: ",
      paste(unsupported_names, collapse = ", "),
      ". Variables belonging to different likelihoods cannot be modeled jointly."
    )

  }

  #### Gaussian residual-dependency pairs ####

  if(length(gaussian) > 1L) {

    keep <- error_covs$lhs %in% gaussian &
      error_covs$rhs %in% gaussian &
      error_covs$lhs != error_covs$rhs

    gaussian_pairs <- error_covs[keep, , drop = FALSE]

    if(nrow(gaussian_pairs) > 0L) {
      dependencies$gaussian_pairs <- gaussian_pairs
    }

  }

  #### Multinomial residual-dependency pairs ####

  if(length(multinomial) > 1L) {

    keep <- error_covs$lhs %in% multinomial &
      error_covs$rhs %in% multinomial &
      error_covs$lhs != error_covs$rhs

    multinomial_pairs <- error_covs[keep, , drop = FALSE]

    if(nrow(multinomial_pairs) > 0L) {
      dependencies$multinomial_pairs <- multinomial_pairs
      dependencies$multinomial_groups <- group_connected_pairs(multinomial_pairs)
    }

  }

  #### Return ####

  return(dependencies)

}

check_mvgaussian <- function(gaussian, dependencies = NULL) {

  # If at least two items are gaussian, check which of them are involved in
  # covariance structures in the model argument so they are modeled with a
  # multivariate normal distribution. Create also a target matrix where TRUE
  # means that a given covariance is estimated and FALSE means that it is fixed
  # to zero. The diagonal of target should be FALSE because variances are
  # not estimated directly but parameterized as exp(log variances):

  ngaussian <- length(gaussian)
  mvgaussian <- target <- NULL

  if(ngaussian > 1L && !is.null(dependencies$gaussian_pairs)) {

    error_covs <- dependencies$gaussian_pairs

    candidate_mvgaussian <- unique(c(error_covs$lhs, error_covs$rhs))

    if(length(candidate_mvgaussian) > 1L) {

      mvgaussian <- candidate_mvgaussian
      nmvgaussian <- length(mvgaussian)

      target <- matrix(
        FALSE,
        nrow = nmvgaussian,
        ncol = nmvgaussian,
        dimnames = list(mvgaussian, mvgaussian)
      )

      idx <- cbind(
        match(error_covs$lhs, mvgaussian),
        match(error_covs$rhs, mvgaussian)
      )

      target[idx] <- TRUE
      target[idx[, 2:1, drop = FALSE]] <- TRUE

      # Remove the variables in error_covs from gaussian:
      gaussian <- gaussian[!(gaussian %in% mvgaussian)]
      # These removed variables will be only present in mvgaussian

    }
  }

  result <- list(gaussian = gaussian,
                 mvgaussian = mvgaussian,
                 target = target)

  return(result)

}

check_mvmultinomial <- function(multinomial, dependencies = NULL, patterns) {

  mvmultinomial <- list(any_mvmultinomial = FALSE)

  if(multinomial$any_multinomial && !is.null(dependencies$multinomial_pairs)) {

    list2env(multinomial, envir = environment())

    error_covs <- dependencies$multinomial_pairs

    if(nrow(error_covs) > 0L) {

      npairs <- nrow(error_covs)
      pairs <- vector("list", length = npairs)
      loginter_names <- vector("list", length = npairs)

      for(h in seq_len(npairs)) {

        pairs[[h]] <- c(error_covs[h, 1], error_covs[h, 2])
        loginter_names[[h]] <- paste("log_", pairs[[h]], collapse = "x",
                                     sep = "")
      }

      names(pairs) <- unlist(lapply(pairs, FUN = paste, collapse = "."))

      removed_multinomial <- unique(unlist(pairs))
      keep <- multinomial_names[!(multinomial_names %in% removed_multinomial)]

      groups <- dependencies$multinomial_groups
      indep_pairs <- groups$pairs
      indep_pairs_list <- groups$elements
      joint_names <- vapply(indep_pairs_list, paste, character(1), collapse = ".")
      names(indep_pairs) <- names(indep_pairs_list) <- joint_names
      joint_levels <- lapply(indep_pairs_list, FUN = \(x) {
        make.unique(do.call(paste, c(expand.grid(multinomial_factor_levels[x]),
                                     sep = ".")))
      })
      new_levels <- c(multinomial_factor_levels[keep], joint_levels)
      new_K <- unlist(lapply(new_levels, FUN = length))
      new_J <- length(new_levels)
      njoints <- length(joint_levels)
      multinomial_factor_levels_numeric <-
        setNames(lapply(multinomial_factor_lengths, seq_len),
                 names(multinomial_factor_lengths))
      joint_orderings <- lapply(indep_pairs_list, FUN = \(x) {
        expand.grid(multinomial_factor_levels_numeric[x])
      })

      recoded <- as.data.frame(patterns_multinomial[, keep, drop = FALSE])
      partial_cells <- setNames(vector("list", njoints), joint_names)
      for(name in joint_names) {
        vars <- indep_pairs_list[[name]]
        codes <- patterns_multinomial[, vars, drop = FALSE]
        sizes <- multinomial_factor_lengths[vars]
        # The first item varies fastest in expand.grid().
        strides <- cumprod(c(1, head(sizes, -1L)))
        index <- as.integer(codes %*% strides)
        partial <- is.na(index) & rowSums(!is.na(codes)) > 0L
        if(any(partial)) {
          # Equal integer codes identify exactly the same observed event.
          observed <- codes[partial, , drop = FALSE]
          keys <- do.call(paste, as.data.frame(observed))
          unique_keys <- unique(keys)
          index[partial] <- new_K[name] + match(keys, unique_keys) - 1L
          cells <- as.matrix(joint_orderings[[name]]) - 1L
          partial_cells[[name]] <- lapply(match(unique_keys, keys), function(r) {
            known <- !is.na(observed[r, ])
            matches <- sweep(cells[, known, drop = FALSE], 2L, observed[r, known], "==")
            which(rowSums(matches) == sum(known))
          })
        }
        recoded[[name]] <- index
      }
      patterns_mvmultinomial_recoded <- as.matrix(recoded)
      patterns_mvmultinomial <- as.data.frame(Map(function(index, levels) {
        factor(index, levels = seq_along(levels)-1L, labels = levels, ordered = TRUE)
      }, recoded, new_levels), optional = TRUE)
      joints <- patterns_mvmultinomial[joint_names]

      nremoved_multinomial <- length(removed_multinomial)
      removed_logmultinomial <- removed_multinomial
      removed_multinomial_factor_levels <-
        multinomial_factor_levels[removed_multinomial]
      removed_multinomial_factor_lengths <-
        multinomial_factor_lengths[removed_multinomial]

      mvmultinomial <- list(
        any_mvmultinomial = TRUE,
        npairs = npairs,
        pairs = pairs,
        joints = joints,
        loginter_names = loginter_names,
        removed_multinomial = removed_multinomial,
        new_J = new_J,
        new_K = new_K,
        patterns_mvmultinomial = patterns_mvmultinomial,
        patterns_mvmultinomial_recoded = patterns_mvmultinomial_recoded,
        nremoved_multinomial = nremoved_multinomial,
        removed_logmultinomial = removed_logmultinomial,
        removed_multinomial_factor_levels =
          removed_multinomial_factor_levels,
        removed_multinomial_factor_lengths =
          removed_multinomial_factor_lengths,
        indep_pairs = indep_pairs,
        indep_pairs_list = indep_pairs_list,
        new_levels = new_levels,
        njoints = njoints,
        joint_orderings = joint_orderings
      )
      mvmultinomial$partial_cells <- partial_cells

    }

  }

  return(mvmultinomial)

}

make_patterns <- function(data, weights = NULL, any_continuous) {

  nobs <- nrow(data)

  if(any_continuous) {

    npatterns <- nobs
    pattern_names <- rownames(data)

    pattern_weights <- if(is.null(weights)) {
      rep(1, nobs)
    } else {
      weights
    }

    result <- list(
      patterns = data,
      npatterns = npatterns,
      pattern_names = pattern_names,
      pattern_weights = pattern_weights,
      full2short = seq_len(npatterns),
      short2full = seq_len(npatterns)
    )

    return(result)
  }

  dt <- data.table::as.data.table(data)
  data_names <- colnames(data)
  # Keep the same group identity for counting and expanding the patterns.
  first_column <- tail(make.unique(c(data_names, ".first")), 1L)
  dt[, (first_column) := .I[1L], by = data_names]
  first <- dt[[first_column]]
  full2short <- unique(first)
  short2full <- match(first, full2short)
  npatterns <- length(full2short)
  pattern_names <- paste("pattern", seq_len(npatterns), sep = "")
  patterns <- as.matrix(data[full2short, , drop = FALSE])
  rownames(patterns) <- pattern_names

  pattern_weights <- if(is.null(weights)) {
    tabulate(short2full, npatterns)
  } else {
    as.numeric(rowsum(weights, short2full, reorder = FALSE))
  }

  result <- list(
    patterns = patterns,
    npatterns = npatterns,
    pattern_names = pattern_names,
    pattern_weights = pattern_weights,
    full2short = full2short,
    short2full = short2full
  )

  return(result)
}

#### Structural after measurement methods ####

lca_bakk_kuha <- function(data,
                          nclasses = NULL,
                          gaussian = NULL,
                          multinomial = NULL,
                          covariates = NULL,
                          outcomes = NULL,
                          penalties = TRUE,
                          model = NULL,
                          weights = NULL,
                          start = NULL,
                          control = NULL,
                          do.fit = TRUE,
                          verbose = TRUE,
                          se = FALSE) {

  # This is the Bakk and Kuha method for estimating covariates:
  # https://bpspsychub.onlinelibrary.wiley.com/doi/10.1111/bmsp.12227

  #### Step 1: Measurement model ####

  fit1 <- lca(data = data,
              nclasses = nclasses,
              gaussian = gaussian,
              multinomial = multinomial,
              covariates = NULL,
              outcomes = NULL,
              penalties = penalties,
              model = model,
              weights = weights,
              start = start,
              adjustment = "none",
              control = control,
              do.fit = do.fit,
              verbose = verbose,
              se = se)

  #### Step 2: Fitting the structural part and fixing the measurement part ####

  fit2 <- lca(data = data,
              nclasses = nclasses,
              gaussian = gaussian,
              multinomial = multinomial,
              covariates = covariates,
              outcomes = outcomes,
              penalties = penalties,
              model = c(model, fit1),
              weights = weights,
              start = start,
              adjustment = "none",
              control = control,
              do.fit = do.fit,
              verbose = verbose,
              se = se)

  #### Result ####

  return(fit2)

}

lca_ml <- function(data,
                   nclasses = NULL,
                   gaussian = NULL,
                   multinomial = NULL,
                   covariates = NULL,
                   outcomes = NULL,
                   penalties = TRUE,
                   model = NULL,
                   weights = NULL,
                   start = NULL,
                   control = NULL,
                   do.fit = TRUE,
                   verbose = TRUE,
                   classification = "modal",
                   se = FALSE) {

  # This code runs the three-steps method of LatentGold with options:
  # Analysis: Covariates
  # Classification: Modal / Proportional
  # Adjustment: ML

  #### Step 1: Measurement model ####

  classification <- match.arg(classification, c("modal", "prop"))
  data <- as.data.frame(data)
  # A dependency belongs to the stage that observes both variables.
  blocks <- if(inherits(model, "llca")) list(model) else model
  pairs <- extract_cov_pairs(blocks)
  measurement_model <- blocks
  if(!is.null(pairs)) {
    items <- c(gaussian, multinomial)
    distal <- unlist(outcomes, use.names = FALSE)
    first <- pairs$lhs %in% items & pairs$rhs %in% items
    last <- pairs$lhs %in% distal & pairs$rhs %in% distal
    if(any(!first & !last)) {
      stop("Each ML-adjusted residual dependency must link two indicators or two distal outcomes.")
    }
    syntax <- vapply(blocks, function(block) {
      is.character(block) && any(grepl("~~", block, fixed = TRUE))
    }, logical(1L))
    statements <- paste(pairs$lhs, "~~", pairs$rhs)
    blocks <- blocks[!syntax]
    measurement_model <- c(blocks, as.list(statements[first]))
  }
  structural_model <- blocks[!vapply(blocks, inherits, logical(1L), what = "llca")]
  if(!is.null(pairs)) structural_model <- c(structural_model, as.list(statements[last]))
  if(!is.null(rownames(measurement_model$beta))) {
    intercept <- rownames(measurement_model$beta) == "(Intercept)"
    measurement_model$beta <- if(any(intercept)) measurement_model$beta[intercept, , drop = FALSE]
  }
  fit1 <- lca(data = data,
              nclasses = nclasses,
              gaussian = gaussian,
              multinomial = multinomial,
              covariates = NULL,
              outcomes = NULL,
              penalties = penalties,
              model = measurement_model,
              weights = weights,
              start = start,
              adjustment = "none",
              control = control,
              do.fit = do.fit,
              verbose = verbose)

  #### Step 2: Classification probabilities and assignments ####

  assignment <- .ml_classification(fit1, classification, derivatives = FALSE)
  class_error <- assignment$D
  if(any(!is.finite(class_error)) || any(colSums(class_error) == 0)) {
    stop("ML adjustment requires positive mass for each latent and assigned class.")
  }
  if(any(class_error == 0)) {
    stop("A classification-error probability is zero. Its reference logit is undefined.")
  }
  person <- seq_len(nrow(data))
  case_weights <- if(is.null(weights)) rep(1, length(person)) else weights
  pattern <- fit1@dataList$short2full
  if(classification == "modal") {
    state <- max.col(assignment$posterior, ties.method = "first")[pattern]
  } else {
    state <- rep(seq_len(nclasses), times = length(person))
    person <- rep(person, each = nclasses)
    weights <- case_weights[person] * assignment$posterior[cbind(pattern[person], state)]
    keep <- weights > 0
    person <- person[keep]
    state <- state[keep]
    weights <- weights[keep]
    data <- data[person, , drop = FALSE]
  }
  data$states <- factor(state, levels = seq_len(nclasses))

  # The states block has assigned classes in rows and latent classes in columns.
  log_class_error <- log(class_error) - log(class_error[, 1L])
  states_model <- rbind(t(class_error), t(log_class_error))
  rownames(states_model) <- c(
    paste0("prob(", seq_len(nclasses), ")"),
    paste0("logprob(", seq_len(nclasses), ")")
  )
  colnames(states_model) <- paste("Class", seq_len(nclasses), sep = "")
  structural_model$states <- states_model

  #### Step 3: Fitting the structural part using the states ####

  fit2 <- lca(data = data,
              nclasses = nclasses,
              multinomial = "states",
              covariates = covariates,
              outcomes = outcomes,
              model = structural_model,
              weights = weights,
              penalties = penalties,
              start = start,
              adjustment = "none",
              control = control,
              do.fit = do.fit,
              verbose = verbose)

  #### Multistage object ####

  result <- as_multistage_llca(fit = fit2,
                               previous_models = list(fit1))
  # Missing structural covariates can remove rows from the second fit.
  retained <- match(rownames(fit2@dataList$data), rownames(data))
  result@modelInfo$ml_assignment <- list(classification = classification,
                                         person = person[retained],
                                         state = state[retained],
                                         weights = case_weights)
  if(se && do.fit) result <- .fit_with_uncertainty(result)

  #### Result ####

  return(result)

}

#### Function to create a multistage llca object ####

as_multistage_llca <- function(fit, previous_models = list()) {

  if(!inherits(fit, "llca")) {
    stop("fit must inherit from class 'llca'.")
  }
  if(!is.list(previous_models)) {
    previous_models <- list(previous_models)
  }

  previous_models <- c(fit@extra, previous_models)
  previous_models <- previous_models[
    vapply(previous_models,
           FUN = \(x) inherits(x, "latent"),
           FUN.VALUE = logical(1L))
  ]
  if(!is.null(fit@dataList$lengths) ||
     any(vapply(previous_models, \(x) !is.null(x@dataList$lengths), logical(1L)))) {
    stop("Multistage fitting is not yet implemented for temporal models.")
  }

  result <- new("multistage_llca",
                version            = fit@version,
                call               = fit@call,
                timing             = fit@timing,
                dataList           = fit@dataList,
                modelInfo          = fit@modelInfo,
                Optim              = fit@Optim,
                parameters         = fit@parameters,
                transformed_pars   = fit@transformed_pars,
                extra              = previous_models)

  #### Result ####

  return(result)

}

#### Objects for items with a given conditional likelihood ####

objects_multinomial_lca <- function(data, patterns, multinomial, nclasses, model = NULL) {

  nmultinomial <- length(multinomial) # Number of multinomial items
  any_multinomial <- ifelse(nmultinomial > 0L, TRUE, FALSE)
  multinomial_names <- multinomial
  multinomial <- list(any_multinomial = any_multinomial,
                      nmultinomial = nmultinomial,
                      multinomial_names = multinomial_names)

  nobs <- nrow(data)

  # Transform multinomial variables into factors:

  if(any_multinomial) {

    # Transform multinomial variables into factors and drop unused levels:
    measurement <- lapply(data[, multinomial_names, drop = FALSE],
                          FUN = function(x) droplevels(factor(x)))

    # A fully fixed probability table can specify categories even when no
    # person assigned to one of them has complete structural covariates.
    fixed <- list()
    if(is.list(model)) {
      for(name in intersect(multinomial_names, names(model))) {
        block <- model[[name]]
        categories <- levels(data[[name]])
        K <- length(categories)
        if(K && is.matrix(block) && is.numeric(block) && all(is.finite(block)) &&
           identical(dim(block), c(K*2L, as.integer(nclasses))) &&
           identical(rownames(block), c(paste0("prob(", categories, ")"),
                                        paste0("logprob(", categories, ")"))) &&
           (K == 1L || nlevels(measurement[[name]]) < K)) {
          measurement[[name]] <- data[[name]]
          fixed[[name]] <- block
        }
      }
    }

    # Save levels of factor variables:
    multinomial_factor_levels <- lapply(measurement, levels)
    multinomial_factor_lengths <- unlist(lapply(multinomial_factor_levels,
                                                 FUN = length))
    multinomial_reference <- lapply(multinomial_factor_levels,
                                    FUN = \(x) x[1])

    multinomial_prob_rows <- lapply(multinomial_factor_lengths,
                                    FUN = seq_len)
    multinomial_log_rows <- lapply(multinomial_factor_lengths,
                                   FUN = \(x) x + seq_len(x))
    multinomial_rownames <- lapply(multinomial_factor_levels,
                                   FUN = \(x) c(paste0("prob(", x, ")"),
                                                paste0("logprob(", x, ")")))

    problem <- multinomial_factor_lengths < 2L & !multinomial_names %in% names(fixed)
    if(any(problem)) {
      stop("Multinomial variable(s) ",
           paste0("'", multinomial_names[problem], "'", collapse = ", "),
           " have fewer than two observed categories.")
    }

    # Transform the factor variables into integers:
    measurement <- as.data.frame(lapply(measurement, FUN = function(col) {
      if(is.factor(col)) as.integer(col) - 1L else col
    }))

    multinomial <- list(
      multinomial_names = multinomial_names,
      logmultinomial_names = multinomial_names,
      nmultinomial = nmultinomial,
      multinomial_factor_levels = multinomial_factor_levels,
      multinomial_factor_lengths = multinomial_factor_lengths,
      multinomial_reference = multinomial_reference,
      multinomial_prob_rows = multinomial_prob_rows,
      multinomial_log_rows = multinomial_log_rows,
      multinomial_rownames = multinomial_rownames
    )

    # For starting values:
    pi_hat_list <- list()
    eta_hat_list <- list()
    j <- 1L
    for(name in multinomial_names) {

      if(name %in% names(fixed)) {
        pi_hat_list[[j]] <- fixed[[name]][multinomial_prob_rows[[j]], , drop = FALSE]
        eta_hat_list[[j]] <- fixed[[name]][multinomial_log_rows[[j]], , drop = FALSE]
        j <- j+1L
        next
      }
      int_vector <- measurement[, name]
      int_vector <- int_vector[!is.na(int_vector)] # Remove missing values
      nsize <- length(int_vector)
      props <- count(int_vector, nsize, multinomial_factor_lengths[j]) / nsize
      pi_hat_list[[j]] <- props %*% t(rep(1, nclasses))
      log_props <- log(props)
      eta_hat_list[[j]] <- (log_props-log_props[1]) %*%
        t(rep(1, nclasses))
      j <- j+1L

    }

    multinomial$eta_hat_list <- eta_hat_list
    multinomial$pi_hat_list <- pi_hat_list
    multinomial$pi_hat_vector <- pi_hat_vector <- unlist(pi_hat_list)
    multinomial$vars <- (1-pi_hat_vector)/(nobs*pi_hat_vector)
    multinomial$sds <- sqrt(multinomial$vars)
    multinomial$Ks <- length(unlist(eta_hat_list))
    multinomial$multinomial_names <- multinomial_names
    multinomial$patterns_multinomial <- as.matrix(
      measurement[patterns$full2short, multinomial_names, drop = FALSE])

  }
  multinomial$any_multinomial <- any_multinomial

  return(multinomial)

}

objects_gaussian_lca <- function(data, patterns, gaussian, nclasses) {

  ngaussian <- length(gaussian) # Number of gaussian items
  any_gaussian <- ifelse(ngaussian > 0L, TRUE, FALSE)
  gaussian_names <- gaussian
  gaussian <- list(any_gaussian = any_gaussian,
                   ngaussian = ngaussian,
                   gaussian_names = gaussian_names)

  if(any_gaussian) {

    init_mean <- init_var <- init_logvar <- list()

    j <- 1L
    for(name in gaussian_names) {

      init_mean[[j]] <- rep(mean(data[, name], na.rm = TRUE), times = nclasses)
      v <- stats::var(data[, name], na.rm = TRUE)
      if(!is.finite(v) || v <= 0) {
        stop("Gaussian variable '", name,
             "' has zero, undefined, or non-finite variance.")
      }
      init_var[[j]] <- rep(v, times = nclasses)
      init_logvar[[j]] <- log(init_var[[j]])
      j <- j+1L

    }

    gaussian$init_mean <- init_mean
    gaussian$init_var <- init_var
    gaussian$init_logvar <- init_logvar
    gaussian$patterns_gaussian <- as.matrix(
      data[patterns$full2short, gaussian_names, drop = FALSE])

  }

  return(gaussian)

}

objects_mvgaussian_lca <- function(data, patterns, mvgaussian, nclasses, target) {

  nmvgaussian <- length(mvgaussian) # Number of mvgaussian items
  any_mvgaussian <- ifelse(nmvgaussian > 0L, TRUE, FALSE)
  mvgaussian_names <- mvgaussian
  mvgaussian <- list(any_mvgaussian = any_mvgaussian,
                     nmvgaussian = nmvgaussian,
                     mvgaussian_names = mvgaussian_names,
                     target = target)

  if(any_mvgaussian) {

    init_mean <- init_var <- init_logvar <- init_sigma <- list()
    sigma_names <- paste("Sigma|Class", 1:nclasses, sep = "")
    j <- 1L
    for(name in mvgaussian_names) {

      init_mean[[j]] <- rep(mean(data[, name], na.rm = TRUE), times = nclasses)
      v <- stats::var(data[, name], na.rm = TRUE)
      if(!is.finite(v) || v <= 0) {
        stop("Gaussian variable '", name,
             "' has zero, undefined, or non-finite variance.")
      }
      init_var[[j]] <- rep(v, times = nclasses)
      init_logvar[[j]] <- log(init_var[[j]])
      j <- j+1L

    }

    sigma <- cov(data[, mvgaussian_names, drop = FALSE], use = "pairwise.complete.obs")
    # Start pairs without joint observations at zero covariance.
    sigma[is.na(sigma)] <- 0
    init_sigma <- rep(list(sigma), nclasses)

    mvgaussian$sigma_names <- sigma_names
    mvgaussian$init_mean <- init_mean
    mvgaussian$init_logvar <- init_logvar
    mvgaussian$init_var <- init_var
    mvgaussian$init_sigma <- init_sigma
    mvgaussian$patterns_mvgaussian <- as.matrix(
      data[patterns$full2short, mvgaussian_names, drop = FALSE])

  }

  return(mvgaussian)

}

#### Functions for conditional likelihood model structures ####

model_multinomial_lca <- function(nclasses, dataList) {

  list2env(dataList$multinomial, envir = environment())
  list2env(dataList$mvmultinomial, envir = environment())

  class_names <- dataList$class_names
  list_struct <- list()
  k <- 1L

  # Model for multinomial items:
  if(any_multinomial) {

    if(any(multinomial_factor_lengths > 30)) {
      stop("You cannot use a multinomial likelihood to model a variable with more than 30 unique categories")
    }

    # Probabilities and log-probability parameters coexist in the same item
    # matrix. The first K rows contain probabilities and the following K rows
    # contain the log parameters. For items in a residual-dependency block,
    # the probabilities are marginal and the log parameters are conditional
    # on the other variables being at their reference levels.
    for(j in seq_len(nmultinomial)) {

      list_struct[[k]] <- list(
        name = multinomial_names[j],
        type = "matrix",
        dim = c(2L*multinomial_factor_lengths[j], nclasses),
        rownames = multinomial_rownames[[j]],
        colnames = class_names
      )
      k <- k+1L

    }

    if(any_mvmultinomial) {

      for(h in seq_len(npairs)) {

        levels1 <- multinomial_factor_levels[[pairs[[h]][1]]]
        levels2 <- multinomial_factor_levels[[pairs[[h]][2]]]

        list_struct[[k]] <- list(name = loginter_names[[h]],
                                 type = "matrix",
                                 dim = c(length(levels1), length(levels2)),
                                 rownames = levels1,
                                 colnames = levels2)
        k <- k+1L

      }

      # Joint multinomial variables follow the same structure: probabilities
      # first and joint log probabilities afterwards.
      for(h in seq_len(njoints)) {

        joint_name <- paste(indep_pairs_list[[h]], collapse = ".")
        joint_levels_h <- new_levels[[joint_name]]
        partial <- seq_along(dataList$mvmultinomial$partial_cells[[joint_name]])

        list_struct[[k]] <- list(
          name = joint_name,
          type = "matrix",
          dim = c(2L*new_K[joint_name] + length(partial), nclasses),
          rownames = c(paste0("prob(", joint_levels_h, ")"),
                       paste0("logprob(", joint_levels_h, ")"),
                       if(length(partial)) paste0("marginal(", partial, ")")),
          colnames = class_names
        )
        k <- k+1L

      }

    }

  }

  return(list_struct)

}

model_gaussian_lca <- function(nclasses, dataList) {

  list2env(dataList$gaussian, envir = environment())

  class_names <- dataList$class_names
  list_struct <- list()
  k <- 1L

  # Model for gaussian items:
  if(any_gaussian) {

    for(name in gaussian_names) {

      list_struct[[k]] <- list(name = name,
                               type = "matrix",
                               dim = c(4L, nclasses),
                               rownames = c("mean",
                                            "stdv",
                                            "var",
                                            "log(var)"),
                               colnames = class_names)
      k <- k+1L

    }

  }

  return(list_struct)

}

model_mvgaussian_lca <- function(nclasses, dataList) {

  list2env(dataList$mvgaussian, envir = environment())

  class_names <- dataList$class_names
  list_struct <- list()
  k <- 1L

  # Model for multivariate normal items:
  if(any_mvgaussian) {

    for(name in mvgaussian_names) {

      list_struct[[k]] <- list(name = name,
                               type = "matrix",
                               dim = c(4L, nclasses),
                               rownames = c("mean",
                                            "stdv",
                                            "var",
                                            "log(var)"),
                               colnames = class_names)
      k <- k+1L

    }

    # Sigma:
    for(j in seq_len(nclasses)) {

      # Set the name of the conditional covariances:
      sigma_labels <- matrix(
        paste0(
          rep(mvgaussian_names, times = nmvgaussian),
          "~~",
          rep(mvgaussian_names, each = nmvgaussian),
          "|Class",
          j
        ),
        nrow = nmvgaussian,
        ncol = nmvgaussian,
        dimnames = list(mvgaussian_names, mvgaussian_names)
      )
      # Fix the labels of the univariate gaussian model (variances)
      diag(sigma_labels) <- paste(mvgaussian_names,
                                  "[3,",
                                  j, "]",
                                  sep = "")

      list_struct[[k]] <- list(name = sigma_names[j],
                               type = "matrix",
                               dim = c(nmvgaussian, nmvgaussian),
                               rownames = mvgaussian_names,
                               colnames = mvgaussian_names,
                               symmetric = TRUE,
                               labels = sigma_labels)
      k <- k+1L

    }

  }

  return(list_struct)

}

#### Functions for conditional likelihood model constraints ####

constraints_beta_lca <- function(dataList, param, trans) {

  # Fix the first column for identification:
  param$beta <- trans$beta
  param$beta[, 1] <- "0"

  return(param)

}

constraints_multinomial_lca <- function(dataList, param, trans) {

  list2env(dataList$multinomial, envir = environment())
  list2env(dataList$mvmultinomial, envir = environment())

  if(any_multinomial) {

    # The probability rows are transformed quantities and therefore fixed in
    # param. The first log-probability row is fixed to zero for identification.
    for(j in seq_len(nmultinomial)) {

      name <- multinomial_names[j]
      prob_rows <- multinomial_prob_rows[[j]]
      log_rows <- multinomial_log_rows[[j]]

      param[[name]] <- trans[[name]]
      param[[name]][prob_rows, ] <- "1"
      param[[name]][log_rows[1L], ] <- "0"

    }

    if(any_mvmultinomial) {

      param[unlist(loginter_names)] <- trans[unlist(loginter_names)]
      for(j in seq_len(npairs)) {
        param[[loginter_names[[j]]]][1, ] <- "0"
        param[[loginter_names[[j]]]][, 1] <- "0"
      }

    }

  }

  return(param)

}

constraints_gaussian_lca <- function(dataList, param, trans) {

  list2env(dataList$gaussian, envir = environment())

  if(any_gaussian) {

    # Fix the standard deviations just to avoid that they are taken
    # as parameters and not as fixed parameters:
    param[gaussian_names] <- lapply(trans[gaussian_names],
                                    FUN = \(x) {
                                      x[c("stdv", "var"), ] <- "1";
                                      return(x)
                                    })

  }

  return(param)

}

constraints_mvgaussian_lca <- function(dataList, param, trans) {

  list2env(dataList$mvgaussian, envir = environment())

  if(any_mvgaussian) {

    # param[mvgaussian_names] <- trans[mvgaussian_names]
    param[mvgaussian_names] <- lapply(trans[mvgaussian_names],
                                      FUN = \(x) {
                                        x[c("stdv", "var"), ] <- "1";
                                        return(x)
                                      })

    ordering <- rownames(trans[[sigma_names[1]]])
    target <- target[ordering, ordering]
    nclasses <- dataList$nclasses
    for(j in 1:nclasses) {
      param[[sigma_names[j]]] <- diag(nmvgaussian)
      param[[sigma_names[j]]][target] <- trans[[sigma_names[j]]][target]
      # diag(param[[sigma_names[j]]]) <- diag(trans[[sigma_names[j]]])
      dimnames(param[[sigma_names[j]]]) <- dimnames(trans[[sigma_names[j]]])
    }

  }

  return(param)

}

#### Function for fixed parameters and equality constraints ####

apply_model_lca <- function(model, llca_models, param, trans, control) {

  #### User-specified parameter blocks ####

  if(!is.null(model)) {

    nm <- intersect(names(model), names(param))
    nm <- nm[!vapply(model[nm], is.null, logical(1L))]

    for(j in nm) {
      param[[j]] <- insert_partial_object(param[[j]], model[[j]],
                                          object_name = j)
    }

  }

  #### Parameters fixed from previous llca models ####

  if(length(llca_models) > 0L) {

    llca_models <- expand_llca_models(llca_models)

    fixed_values <- numeric(0L)

    for(obj in llca_models) {

      old_blocks <- intersect(names(obj@modelInfo$param),
                              names(obj@parameters))

      old_labels <- unlist(obj@modelInfo$param[old_blocks],
                           use.names = FALSE)

      old_values <- unlist(obj@parameters[old_blocks],
                           use.names = FALSE)

      keep <- !is.na(old_labels) & is.na(suppressWarnings(as.numeric(old_labels)))

      if(isTRUE(control$free_beta)) {
        keep <- keep & !grepl("^beta\\[", old_labels)
      }

      old_labels <- old_labels[keep]
      old_values <- old_values[keep]

      names(old_values) <- old_labels

      # If repeated labels occur across llca objects, the last value is used:
      fixed_values[names(old_values)] <- old_values
      if(!is.null(obj@modelInfo$ml_assignment)) {
        K <- obj@dataList$nclasses
        rows <- K + seq_len(K)[-1L]
        labels <- obj@modelInfo$trans$states[rows, , drop = FALSE]
        fixed_values[labels] <- obj@parameters$states[rows, , drop = FALSE]
      }

    }

    if(length(fixed_values) > 0L) {

      for(nm in names(param)) {

        x <- param[[nm]]

        idx <- match(as.character(x), names(fixed_values))
        replace <- !is.na(idx)

        if(any(replace)) {
          x[replace] <- fixed_values[idx[replace]]
          param[[nm]] <- x
        }

      }

    }

  }

  #### Equality constraints ####

  # Copy parameter labels into the transformed-parameter structure.
  # Numerical values represent fixed parameters and are not copied here.
  for(nm in names(param)) {

    x <- param[[nm]]

    keep <- !is.na(x) & is.na(suppressWarnings(as.numeric(x)))

    if(any(keep)) {
      trans[[nm]][keep] <- x[keep]
    }

  }

  #### Result ####

  result <- list(param = param, trans = trans)

  return(result)

}

#### Function to recursively collect previous llca models ####

expand_llca_models <- function(models) {

  if(!is.list(models)) {
    models <- list(models)
  }

  result <- list()

  add_model <- function(model) {

    if(!inherits(model, "llca")) {

      #### Result ####

      return(invisible(NULL))

    }

    if(!is.null(model@dataList$lengths)) {
      stop("Multistage fitting is not yet implemented for temporal models.")
    }

    previous <- model@extra
    previous <- previous[
      vapply(previous,
             FUN = \(x) inherits(x, "llca"),
             FUN.VALUE = logical(1L))
    ]

    for(previous_model in previous) {
      add_model(previous_model)
    }

    duplicated <- length(result) > 0L &&
      any(vapply(result,
                 FUN = \(x) identical(x, model),
                 FUN.VALUE = logical(1L)))

    if(!duplicated) {
      result[[length(result)+1L]] <<- model
    }

    #### Result ####

    return(invisible(NULL))

  }

  for(model in models) {
    add_model(model)
  }

  #### Result ####

  return(result)

}

#### Functions for starting values of conditional likelihood model parameters ####

.start_lca <- function(param, dataList, control) {

  if(!is.null(control$fitted_start)) return(list(control$fitted_start[names(param)]))

  # Initial values for the log coefficients (betas):
  # betas are sampled from a normal distribution:
  init_param <- vector("list", length = control$rstarts)

  init_beta <- start_beta_lca(param, dataList, control$rstarts)
  init_multinom <- start_multinomial_lca(param, dataList, control$rstarts)
  init_gauss <- start_gaussian_lca(param, dataList, control$rstarts)
  init_mvgauss <- start_mvgaussian_lca(param, dataList, control$rstarts)
  if(!is.null(dataList$lengths)) {
    # Start with a preference for remaining in the previous state.
    initial <- diag(2, dataList$nclasses)
    initial <- sweep(initial, 2L, initial[1L, ], "-")
    if(!is.null(param$transition_beta)) {
      initial_beta <- array(0, dim(param$transition_beta), dimnames(param$transition_beta))
      if("(Intercept)" %in% colnames(dataList$transition_design)) {
        initial_beta[, , "(Intercept)"] <- initial
      }
    }
  }

  for(i in 1:control$rstarts) {

    init_param[[i]] <- c(init_beta[[i]],
                         init_multinom[[i]],
                         init_gauss[[i]],
                         init_mvgauss[[i]])
    if(!is.null(param$transition_beta)) {
      init_param[[i]]$transition_beta <- initial_beta
    } else if(!is.null(dataList$lengths)) {
      init_param[[i]]$logtransition <- initial
    }

    # Preserve the same order than in param:
    init_param[[i]] <- init_param[[i]][names(param)]

  }

  return(init_param)
}

start_beta_lca <- function(param, dataList, rstarts) {

  pdesign <- dataList$pdesign
  nclasses <- dataList$nclasses

  # Initial values for betas:
  init_param <- vector("list", length = rstarts)
  for(i in 1:rstarts) {

    init_param[[i]]$beta <- matrix(rnorm(pdesign*nclasses),
                                   nrow = pdesign, ncol = nclasses)
    init_param[[i]]$beta[, 1] <- 0
    dimnames(init_param[[i]]$beta) <- dimnames(param$beta)

  }

  return(init_param)

}

start_multinomial_lca <- function(param, dataList, rstarts) {

  list2env(dataList$multinomial, envir = environment())
  list2env(dataList$mvmultinomial, envir = environment())

  nobs <- dataList$nobs
  init_param <- vector("list", length = rstarts)

  for(i in seq_len(rstarts)) {

    init_param[[i]] <- list()

    # Initial values for multinomial items:
    if(any_multinomial) {

      for(j in seq_len(nmultinomial)) {

        name <- multinomial_names[j]
        sds <- sqrt((1-pi_hat_list[[j]])/(nobs*pi_hat_list[[j]]))

        init_logs <- eta_hat_list[[j]] +
          rnorm(length(eta_hat_list[[j]]), 0, sds)
        init_logs[1, ] <- 0

        init_param[[i]][[name]] <- rbind(pi_hat_list[[j]],
                                         init_logs)
        dimnames(init_param[[i]][[name]]) <- dimnames(param[[name]])

      }

      if(any_mvmultinomial) {

        for(j in seq_len(npairs)) {
          dims <- dim(param[[loginter_names[[j]]]])
          init_param[[i]][[loginter_names[[j]]]] <- matrix(
            0,
            nrow = dims[1],
            ncol = dims[2]
          )
          dimnames(init_param[[i]][[loginter_names[[j]]]]) <-
            dimnames(param[[loginter_names[[j]]]])
        }

      }

    }

  }

  return(init_param)

}

start_gaussian_lca <- function(param, dataList, rstarts) {

  list2env(dataList$gaussian, envir = environment())

  nobs <- dataList$nobs
  nclasses <- dataList$nclasses
  init_param <- vector("list", length = rstarts)

  for(i in 1:rstarts) {

    init_param[[i]] <- list()
    j <- 1L

    if(any_gaussian) {

      for(name in gaussian_names) {

        rmean <- init_mean[[j]] + rnorm(nclasses,
                                        mean = 0,
                                        sd = sqrt(init_var[[j]]/nobs))
        init_param[[i]][[name]] <- rbind(rmean,
                                         sqrt(init_var[[j]]),
                                         init_var[[j]],
                                         init_logvar[[j]])
        dimnames(init_param[[i]][[name]]) <-
          dimnames(param[[name]])
        j <- j+1L

      }

    }

  }

  return(init_param)

}

start_mvgaussian_lca <- function(param, dataList, rstarts) {

  list2env(dataList$mvgaussian, envir = environment())

  nobs <- dataList$nobs
  nclasses <- dataList$nclasses
  init_param <- vector("list", length = rstarts)

  for(i in 1:rstarts) {

    init_param[[i]] <- list()
    j <- 1L

    # Initial values for multivariate gaussian items:
    if(any_mvgaussian) {

      for(name in mvgaussian_names) {

        rmean <- init_mean[[j]] + rnorm(nclasses,
                                        mean = 0,
                                        sd = sqrt(init_var[[j]]/sqrt(nobs)))
        init_param[[i]][[name]] <- rbind(rmean,
                                         sqrt(init_var[[j]]),
                                         init_var[[j]],
                                         init_logvar[[j]])
        dimnames(init_param[[i]][[name]]) <-
          dimnames(param[[name]])
        j <- j+1L

      }

      for(j in 1:nclasses) {

        init_param[[i]][[sigma_names[j]]] <- init_sigma[[j]]
        dimnames(init_param[[i]][[sigma_names[j]]]) <- dimnames(param[[sigma_names[j]]])

      }

    }

  }

  return(init_param)

}

.check_start <- function(start) {

  if(!is.list(start)) {
    stop("start must be NULL or a named list.")
  }

  if(is.null(names(start)) ||
     anyNA(names(start)) ||
     any(names(start) == "") ||
     anyDuplicated(names(start))) {
    stop("start must have unique, non-empty names.")
  }

  invisible(NULL)

}

#### Function to replace starting values with custom values ####

custom_init_param <- function(start, init_param) {

  #### Check inputs ####

  if(is.null(start)) {

    #### Result ####

    return(init_param)

  }

  .check_start(start)

  start_names <- names(start)
  start_names <- start_names[!vapply(start, is.null, logical(1L))]

  if(length(start_names) == 0L) {

    #### Result ####

    return(init_param)

  }

  if(length(init_param) == 0L) {
    stop("init_param does not contain initial parameter values.")
  }

  unknown <- setdiff(start_names, names(init_param[[1L]]))

  if(length(unknown) > 0L) {
    stop("Unknown starting-value object(s): ",
         paste(unknown, collapse = ", "))
  }

  #### Custom initial values ####

  for(nm in start_names) {

    if(!is.numeric(start[[nm]])) {
      stop("Starting values for '", nm, "' must be numeric.")
    }

    for(i in seq_along(init_param)) {

      init_param[[i]][[nm]] <-
        insert_partial_object(init_param[[i]][[nm]],
                              start[[nm]],
                              object_name = nm)

    }

  }

  #### Result ####

  return(init_param)

}

#### Functions for conditional likelihood transformations ####

transformations_multinomial_lca <- function(trans, dataList) {

  list2env(dataList, envir = environment())
  list2env(multinomial, envir = environment())
  list2env(mvmultinomial, envir = environment())

  npatterns <- dataList$npatterns
  nclasses <- dataList$nclasses
  transforms <- list()
  k <- 1L

  # Conditional item likelihoods (multinomial):
  if(any_multinomial) {

    if(!any_mvmultinomial) removed_multinomial <- character(0L)

    multinomial_softmax_names <- multinomial_names[
      !(multinomial_names %in% removed_multinomial)
    ]

    # Softmax transformations for ordinary multinomial items. Probabilities
    # occupy the first K rows and log parameters the following K rows.
    for(name in multinomial_softmax_names) {

      j <- match(name, multinomial_names)
      prob_rows <- multinomial_prob_rows[[j]]
      log_rows <- multinomial_log_rows[[j]]

      for(i in seq_len(nclasses)) {

        transforms[[k]] <- list(
          transform = "softmax",
          parameters_in = list(trans[[name]][log_rows, i]),
          parameters_out = list(trans[[name]][prob_rows, i])
        )
        k <- k+1L

      }

    }

    # Model for the joint probabilities:
    if(any_mvmultinomial) {

      for(j in seq_len(njoints)) {

        joint_name <- paste(indep_pairs_list[[j]], collapse = ".")
        joint_K <- new_K[joint_name]
        joint_prob_rows <- seq_len(joint_K)
        joint_log_rows <- joint_K + seq_len(joint_K)

        mains_names <- indep_pairs_list[[j]]
        mains <- lapply(mains_names, FUN = function(name) {
          item_j <- match(name, multinomial_names)
          trans[[name]][multinomial_log_rows[[item_j]], , drop = FALSE]
        })
        names(mains) <- mains_names

        inters_lognames <- apply(indep_pairs[[j]], MARGIN = 1,
                                 FUN = \(x) paste("log_", x, sep = "",
                                                  collapse = "x"))
        inters <- trans[inters_lognames]

        orderings <- joint_orderings[[j]][, indep_pairs_list[[j]],
                                           drop = FALSE]

        for(i in seq_len(nclasses)) {

          mains_effects <- lapply(mains, FUN = \(x) x[, i])
          for(l in mains_names) {
            mains_effects[[l]] <- mains_effects[[l]][orderings[, l]]
          }

          inters_effects <- vector("list", length = length(inters_lognames))
          for(l in seq_len(nrow(indep_pairs[[j]]))) {
            rows <- orderings[, indep_pairs[[j]][l, 1]]
            cols <- orderings[, indep_pairs[[j]][l, 2]]
            inters_effects[[l]] <- inters[[l]][cbind(rows, cols)]
          }

          pars_out <- trans[[joint_name]][joint_log_rows, i]
          transforms[[k]] <- list(
            transform = "sum_vectors",
            parameters_in = c(mains_effects, inters_effects),
            parameters_out = list(pars_out)
          )
          k <- k+1L

          pars_in_softmax <- trans[[joint_name]][joint_log_rows, i]
          pars_out_softmax <- trans[[joint_name]][joint_prob_rows, i]
          transforms[[k]] <- list(
            transform = "softmax",
            parameters_in = list(pars_in_softmax),
            parameters_out = list(pars_out_softmax)
          )
          k <- k+1L

          # Marginal probabilities for the variables involved in the joint:
          for(lprob in indep_pairs_list[[j]]) {

            item_j <- match(lprob, multinomial_names)
            prob_rows <- multinomial_prob_rows[[item_j]]
            group_level <- split(pars_out_softmax, orderings[, lprob])
            input <- do.call(Map, c(list(f = c), group_level))

            transforms[[k]] <- list(
              transform = "sum_vectors",
              parameters_in = input,
              parameters_out = list(trans[[lprob]][prob_rows, i])
            )
            k <- k+1L

          }

        }

      }

      # For a partially observed block, sum the probabilities of the complete
      # cells consistent with its observed items. A wholly missing block is skipped.
      partial_cells <- mvmultinomial$partial_cells
      for(name in names(partial_cells)) {
        for(p in seq_along(partial_cells[[name]])) {
          transforms[[k]] <- list(
            transform = "sum_vectors",
            parameters_in = lapply(partial_cells[[name]][[p]], function(r) trans[[name]][r, ]),
            parameters_out = list(trans[[name]][2L*new_K[name] + p, ])
          )
          k <- k+1L
        }
      }
      likelihood_names <- colnames(patterns_mvmultinomial_recoded)
      likelihood_probs <- lapply(likelihood_names, FUN = function(name) {

        K_name <- new_K[name]
        rows <- c(seq_len(K_name), 2L*K_name + seq_along(partial_cells[[name]]))
        trans[[name]][rows, , drop = FALSE]

      })
      names(likelihood_probs) <- likelihood_names

      transforms[[k]] <- list(
        transform = "multinomial",
        parameters_in = list(likelihood_probs, trans$loglik),
        parameters_out = list(trans$loglik),
        extra = list(y = patterns_mvmultinomial_recoded,
                     S = npatterns, J = new_J,
                     I = nclasses, K = vapply(likelihood_probs, nrow, integer(1L)))
      )
      k <- k+1L

    } else {

      K <- unlist(lapply(multinomial_factor_levels, FUN = length))
      item_probs <- lapply(seq_len(nmultinomial), FUN = function(j) {
        trans[[multinomial_names[j]]][multinomial_prob_rows[[j]], ,
                                      drop = FALSE]
      })
      names(item_probs) <- multinomial_names

      transforms[[k]] <- list(
        transform = "multinomial",
        parameters_in = list(item_probs, trans$loglik),
        parameters_out = list(trans$loglik),
        extra = list(y = patterns_multinomial, S = npatterns,
                     J = nmultinomial, I = nclasses, K = K)
      )
      k <- k+1L

    }

  }

  return(transforms)

}

transformations_gaussian_lca <- function(trans, dataList) {

  list2env(dataList$gaussian, envir = environment())

  nclasses <- dataList$nclasses
  npatterns <- dataList$npatterns
  transforms <- list()
  k <- 1L

  # Conditional item likelihoods (gaussian):
  if(any_gaussian) {

    means <- c(do.call(rbind, lapply(trans[gaussian_names],
                                     FUN = \(x) x["mean", ])))
    stdv <- c(do.call(rbind, lapply(trans[gaussian_names],
                                    FUN = \(x) x["stdv", ])))
    vars <- c(do.call(rbind, lapply(trans[gaussian_names],
                                    FUN = \(x) x["var", ])))
    log_vars <- c(do.call(rbind, lapply(trans[gaussian_names],
                                        FUN = \(x) x["log(var)", ])))

    transforms[[k]] <- list(transform = "exponential",
                            parameters_in = list(log_vars),
                            parameters_out = list(vars))
    k <- k+1L

    # transforms[[k]] <- list(transform = "normal",
    #                         parameters_in = list(means, stdv),
    #                         parameters_out = list(trans$loglik[, gauss, ]),
    #                         extra = list(y = y, S = npatterns, J = Jgauss,
    #                                      I = nclasses))

    transforms[[k]] <- list(transform = "normal",
                            parameters_in = list(means, vars, trans$loglik),
                            parameters_out = list(trans$loglik),
                            extra = list(y = patterns_gaussian, S = npatterns,
                                         J = ngaussian, I = nclasses))
    k <- k+1L

    transforms[[k]] <- list(transform = "sqrt_vector",
                            parameters_in = list(vars),
                            parameters_out = list(stdv),
                            extra = list())
    k <- k+1L

  }

  return(transforms)

}

transformations_mvgaussian_lca <- function(trans, dataList) {

  list2env(dataList$mvgaussian, envir = environment())

  npatterns <- dataList$npatterns
  nclasses <- dataList$nclasses
  transforms <- list()
  k <- 1L

  # Conditional item likelihoods (multivariate gaussian):
  if(any_mvgaussian) {

    means <- c(do.call(rbind, lapply(trans[mvgaussian_names],
                                     FUN = \(x) x["mean", ])))
    stdv <- c(do.call(rbind, lapply(trans[mvgaussian_names],
                                    FUN = \(x) x["stdv", ])))
    vars <- c(do.call(rbind, lapply(trans[mvgaussian_names],
                                    FUN = \(x) x["var", ])))
    log_vars <- c(do.call(rbind, lapply(trans[mvgaussian_names],
                                        FUN = \(x) x["log(var)", ])))

    transforms[[k]] <- list(transform = "exponential",
                            parameters_in = list(log_vars),
                            parameters_out = list(vars))
    k <- k+1L

    transforms[[k]] <- list(transform = "sqrt_vector",
                            parameters_in = list(vars),
                            parameters_out = list(stdv),
                            extra = list())
    k <- k+1L

    transforms[[k]] <- list(transform = "mvnormal",
                            parameters_in = list(unlist(means),
                                                 unlist(trans[sigma_names]),
                                                 trans$loglik),
                            parameters_out = list(trans$loglik),
                            extra = list(y = patterns_mvgaussian, S = npatterns,
                                         J = nmvgaussian, I = nclasses))
    # k <- k+1L

  }

  return(transforms)

}

#### Functions for regularization ####

bayes1 <- function(trans, nclasses, alpha, nobs, cov_patterns) {

  estimators <- list()

  if(alpha != 0) {

    # Get the indices corresponding to the unique covariate patterns:
    dt_uniq_X <- data.table::as.data.table(cov_patterns)
    counts_X <- dt_uniq_X[, .(index = .I[1], count = .N), by = names(dt_uniq_X)]
    uniques <- counts_X$index
    U <- length(uniques)
    G <- 1L

    for(i in uniques) {

      estimators[[G]] <- list(estimator = "bayesconst1",
                              parameters = list(trans$class[i, ]),
                              extra = list(K = nclasses,
                                           alpha = alpha,
                                           U = U,
                                           N = nobs,
                                           double_names = paste("P(Class|pattern",
                                                                i, ")", sep = "")))
      G <- G+1L

    }

  }

  return(estimators)

}

bayes2 <- function(trans, multinomial, nclasses, alpha, nobs) {

  estimators <- list()

  if(multinomial$any_multinomial & alpha != 0) {

    list2env(multinomial, envir = environment())

    G <- j <- 1L
    for(name in multinomial_names) {
      for(i in seq_len(nclasses)) {

        pihat <- pi_hat_list[[j]][, i]
        probs_by_class <- trans[[name]][multinomial_prob_rows[[j]], i]

        estimators[[G]] <- list(estimator = "bayesconst2",
                                parameters = list(probs_by_class),
                                extra = list(K = nclasses,
                                             pihat = pihat,
                                             alpha = alpha,
                                             N = nobs,
                                             double_names = paste("P(",
                                                                  name,
                                                                  "|Class", i, ")",
                                                                  sep = "")))
        G <- G+1L

      }
      j <- j+1L
    }

  }

  return(estimators)

}

bayes3 <- function(trans, gaussian, alpha, nclasses, nobs) {

  estimators <- list()

  if(gaussian$any_gaussian & alpha != 0) {

    list2env(gaussian, envir = environment())
    Y <- patterns_gaussian[, gaussian_names, drop = FALSE]
    varshat <- apply(Y, MARGIN = 2, FUN = var, na.rm = TRUE)*(nobs-1)/nobs
    G <- 1L

    for(i in 1:nclasses) {

      vars_by_class <- unlist(lapply(trans[gaussian_names],
                                     FUN = \(x) x["var", i]))
      estimators[[G]] <- list(estimator = "bayesconst3",
                              parameters = list(vars_by_class),
                              extra = list(K = nclasses,
                                           varshat = varshat,
                                           alpha = alpha,
                                           N = nobs,
                                           double_names = paste("vars|Class",
                                                                i, sep = "")))
      G <- G+1L

    }

  }

  return(estimators)

}

bayes4 <- function(trans, mvgaussian, alpha, nclasses, nobs) {

  estimators <- list()

  if(mvgaussian$any_mvgaussian & alpha != 0) {

    list2env(mvgaussian, envir = environment())
    Y <- patterns_mvgaussian[, mvgaussian_names, drop = FALSE]
    D <- diag(apply(Y, MARGIN = 2, FUN = var, na.rm = TRUE)*(nobs-1)/nobs)
    G <- 1L

    for(i in 1:nclasses) {

      estimators[[G]] <- list(estimator = "bayesconst4",
                              parameters = list(trans[[sigma_names[i]]]),
                              extra = list(K = nclasses,
                                           alpha = alpha,
                                           D = D,
                                           J = nmvgaussian,
                                           double_names = paste("Sigma|Class",
                                                                i, sep = "")))
      G <- G+1L

    }

  }

  return(estimators)

}

ridge <- function(trans, lambda, power, nobs) {

  estimators <- list()

  if(nrow(trans$beta) > 1L && !is.null(lambda) && !is.null(power)) {

    if(lambda != 0 && power != 0) {

      estimators[[1]] <- list(estimator = "ridge",
                              parameters = list(trans$beta[-1, ]),
                              extra = list(lambda = lambda,
                                           power = power,
                                           N = nobs,
                                           double_names = paste("Ridge(", power,
                                                                ")_coeffs",
                                                                sep = "")))

    }
  }

  return(estimators)

}

gaussloglik <- function(trans, alpha, nobs, cov_patterns) {

  estimators <- list()

  if(nrow(trans$beta) > 1L && alpha != 0) {

    p <- nrow(trans$beta)-1L
    q <- ncol(trans$beta)
    means <- matrix(0, nrow = p, ncol = q)
    sds <- apply(cov_patterns[, -1, drop = FALSE], MARGIN = 2, sd, na.rm = TRUE)
    sds <- matrix(sds, nrow = p, ncol = q) / alpha

    estimators[[1]] <- list(estimator = "gaussian_loglik",
                            parameters = list(trans$beta[-1, ]),
                            extra = list(means = means,
                                         sds = sds,
                                         alpha = alpha,
                                         N = nobs,
                                         double_names = "Gaussian_coeffs"))

  }

  return(estimators)

}
