# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 25/08/2026
#'
#' Standard Errors for Multistage Latent Models
#'
#' Compute standard errors for a multistage latent model by propagating the
#' joint variance-covariance matrix of parameters estimated in previous stages.
#'
#' @param fit A fitted object inheriting from class \code{"multistage"}.
#' @param type Character string specifying the covariance estimator used at each
#'   estimation stage. Available options are \code{"information"} and
#'   \code{"robust"}.
#' @param parameters Optional parameter specification identifying the parameters
#'   or transformed parameters for which standard errors should be returned. If
#'   \code{NULL}, the reported parameter blocks corresponding to the
#'   top-level model's estimated structures are used.
#' @param digits Non-negative integer specifying the number of decimal places
#'   used in the formatted parameter tables. If \code{NULL}, values are not
#'   rounded.
#' @param ... Additional arguments reserved for future extensions.
#'
#' @details
#' Previous fitted models are obtained from the \code{extra} slot. The sequence
#' of models is ordered from the ultimate ancestor to the top-level model and
#' processed in order. A saved joint covariance for the same inference
#' method supplies all earlier variances and cross-stage covariances.
#'
#' Let \eqn{A} be the joint variance-covariance matrix of the parameters fixed
#' from previous stages, \eqn{P_2} the inverse-Hessian operator of the parameters
#' estimated in the current stage, \eqn{C} the cross-Hessian between
#' previous-stage and current-stage parameters obtained from the corresponding
#' unrestricted model, and \eqn{V_2} the conditional variance-covariance matrix
#' of the current-stage estimator. At each stage the joint covariance matrix is
#' enlarged as
#' \deqn{
#' V =
#' \begin{pmatrix}
#' A & -A C P_2 \\
#' -P_2^\top C^\top A &
#' V_2 + P_2 C^\top A C P_2^\top
#' \end{pmatrix}.
#' }{V(previous, previous) = A; V(previous, current) = -A C P2;
#' V(current, current) = V2 + P2 C' A C P2'.}
#'
#' By default, \eqn{P_2=H_2^{-1}}. If the current-stage control contains
#' \code{se_method = "KKT"} and active equality constraints are available,
#' \eqn{P_2} is the parameter block of the inverse KKT matrix.
#' With \code{se_method = "RH"}, the inverse in tangent coordinates is mapped
#' back to the free-coordinate layout.
#'
#' If \code{type = "robust"}, robust covariance matrices are used for
#' \eqn{V_2} whenever a class-specific robust method is available. The ordinary
#' objective Hessian and, when requested, its KKT-constrained inverse operator
#' are still used for propagation of uncertainty between estimation stages.
#'
#' For ML-adjusted latent class models the measurement model, estimated
#' classification probabilities and structural model share the same people.
#' Both inference types use their joint empirical score covariance. Proportional
#' assignments also contribute through the derivatives of the fractional
#' weights. For modal assignments the derivatives hold the winning classes
#' fixed. Here \eqn{B} is the covariance of the effective structural scores
#' after propagation from the earlier steps.
#'
#' @return A list containing the formatted estimates and standard errors,
#'   variance-covariance matrix, Hessian of the top-level estimated parameters,
#'   final propagation matrix \code{B}, cross-Hessian \code{C}, and the final
#'   joint variance-covariance matrix before propagation to transformed
#'   parameters.
#'
#' @examples
#' set.seed(367)
#' x <- rnorm(400)
#' group <- rbinom(400, 1, plogis(0.8 * x))
#' d <- data.frame(x, y1 = rnorm(400, 2 * group - 1, 0.55),
#'                 y2 = rnorm(400, 1.3 * group - 0.4, 0.65))
#' items <- c("y1", "y2")
#' ctrl <- list(cores = 1L, rstarts = 1L)
#' first <- lca(d, 2L, gaussian = items, penalties = FALSE, control = ctrl)
#' second <- lca(d, 2L, gaussian = items, covariates = "x", model = first,
#'               adjustment = "none", penalties = FALSE, control = ctrl)
#' result <- se(second)
#' result$se
#' dim(result$C)  # Previous coordinates by current coordinates
#'
#' @param x Fitted model or collection of fitted models passed to the method.
#' @method se multistage
#' @export
se.multistage <- function(x, type = "information", parameters = NULL,
                          digits = 4L, ..., fit = x) {
  if(!missing(fit) && !missing(x)) return(.match_legacy_model("fit"))

  #### Check inputs ####

  if(!inherits(fit, "multistage")) {
    stop("fit must inherit from class 'multistage'.")
  }

  if(length(fit@Optim$transparameters) == 0L) {
    stop("The multistage object has not been fitted.")
  }

  type <- match.arg(tolower(type), c("information", "robust"))

  if(!is.null(digits) &&
     (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
      digits < 0L || digits != as.integer(digits))) {
    stop("digits must be NULL or a non-negative integer.")
  }

  if(is.null(parameters)) {

    # parameters <- fit@modelInfo$parameters_labels
    parameters <- fit@modelInfo$trans[names(fit@modelInfo$param)]

  } else {

    selected_parameters <- unique(unlist(parameters))

    if(!all(selected_parameters %in%
            fit@modelInfo$transparameters_labels)) {
      stop("Unknown parameters.")
    }

  }

  .staged_se(fit, type, parameters, digits, isTRUE(list(...)$.compact))
}

#### Joint sampling covariance in the original estimation coordinates ####

.staged_full_model <- function(fit) {
  if(!is.null(fit@modelInfo$ml_assignment)) return(.ml_full_model(fit))
  if(inherits(fit, "multistep")) unrestricted_model_multistep(fit) else unrestricted_model_multistage(fit)
}

.staged_parent <- function(fit) {
  parents <- Filter(function(parent) inherits(parent, "latent"), fit@extra)
  if(inherits(fit, "multistep")) {
    # Ordinary source fits are assembled by label in initial_vcov_multistep().
    parents <- Filter(function(parent) inherits(parent, c("multistep", "multistage")), parents)
  }
  parents <- unique_latent_models_multistep(parents)
  if(!length(parents)) return(NULL)
  if(length(parents) == 1L) return(parents[[1L]])
  immediate_previous_model_multistep(parents)
}

.staged_uncertainty <- function(fit, type = "information", history = FALSE) {
  if(!is.null(fit@modelInfo$uncertainty_unavailable)) {
    stop(fit@modelInfo$uncertainty_unavailable, call. = FALSE)
  }
  deterministic <- inherits(fit, "multistep")
  meta <- .fit_inference(fit)
  ml <- !is.null(fit@modelInfo$ml_assignment)
  cached <- !is.null(meta$joint_vcov) &&
    (ml || deterministic || identical(type, meta$requested_type) || identical(type, meta$type))
  state <- list()
  if(cached) {
    stored <- .fit_uncertainty(fit)
    state <- stored[c("H", "B", "C")]
    state$reported <- stored$vcov
    state$joint_vcov <- meta$joint_vcov
    if(!history) return(state)
  }

  # Follow the sequence once, stopping at the first saved joint covariance.
  parent <- .staged_parent(fit)
  if(ml && !cached) state <- .ml_adjustment_uncertainty(fit, parent)
  previous <- NULL
  if((!ml || history) && inherits(parent, c("multistep", "multistage"))) {
    parent_type <- type
    if(deterministic && inherits(parent, "multistage")) {
      # A deterministic step propagates the covariance selected by its source.
      source_type <- .fit_inference(parent)
      if(identical(source_type$requested_type, "robust") || identical(source_type$type, "robust")) {
        parent_type <- "robust"
      }
    }
    previous <- .staged_uncertainty(parent, parent_type, history)
  }
  if(!cached && !ml) {
    if(is.null(parent) && !deterministic) {
      stop("A multistage object must have a previous fit in its extra slot.")
    }
    full <- .staged_full_model(fit)
    labels <- fit@modelInfo$parameters_labels
    full_labels <- full@modelInfo$parameters_labels
    fixed <- setdiff(full_labels, labels)
    if(!all(labels %in% full_labels)) stop("The unrestricted model is missing current parameter labels.")
    A <- previous$joint_vcov
    if(deterministic) {
      A <- initial_vcov_multistep(fit, fixed, A, parent)
    } else if(is.null(A)) {
      A <- if(type == "robust") robust(parent)$VCOV else information(parent)$VCOV
    }
    if(!all(fixed %in% rownames(A)) || (!deterministic && !length(fixed))) {
      stop("The previous covariance and unrestricted model have incompatible parameter labels.")
    }
    # An earlier coordinate can be needed again beyond this stage.
    carry <- setdiff(rownames(A), full@modelInfo$transparameters_labels)
    prior_labels <- c(fixed, carry)
    A <- A[prior_labels, prior_labels, drop = FALSE]

    # Reuse the conditional Hessian and its inverse when they use the
    # same objective as the estimating equations for this stage.
    conditional <- NULL
    if(!deterministic) {
      conditional <- if(type == "robust") {
        robust(fit, .conditional = TRUE)
      } else {
        information(fit, .conditional = TRUE)
      }
    }
    H <- conditional$objective_H
    P <- conditional$objective_inverse
    if(is.null(H)) H <- hessian(fit)[labels, labels, drop = FALSE]
    if(is.null(P)) P <- invert_hessian_latent(fit, H, labels, object_name = "current-stage Hessian")

    if(length(fixed)) {
      C <- hessian(full)[fixed, labels, drop = FALSE]
    } else {
      C <- matrix(0, 0L, length(labels), dimnames = list(fixed, labels))
    }
    # C is the cross-Hessian. Both covariance blocks use the product A C.
    AC <- A[, fixed, drop = FALSE] %*% C
    B <- crossprod(C, AC[fixed, , drop = FALSE])
    cross <- -AC %*% P
    current <- P %*% B %*% t(P)
    if(!deterministic) current <- current + conditional$VCOV[labels, labels, drop = FALSE]
    v <- rbind(cbind(A, cross), cbind(t(cross), current))
    coordinates <- c(full_labels, carry)
    v <- v[coordinates, coordinates, drop = FALSE]
    state <- list(H = H, B = (B+t(B))/2, C = C, joint_vcov = (v+t(v))/2, full = full)
  }

  if(history) {
    record <- list(class = class(fit)[1L], previous_parameters = rownames(state$C),
                   current_parameters = fit@modelInfo$parameters_labels,
                   H = state$H, C = state$C, B = state$B, joint_vcov = state$joint_vcov)
    state$steps <- c(previous$steps, list(record))
  }
  state
}

.staged_se <- function(fit, type, parameters, digits, compact) {
  deterministic <- inherits(fit, "multistep")
  if(is.null(type) || deterministic) type <- "information"
  state <- .staged_uncertainty(fit, type, history = !compact && deterministic)
  joint <- state$joint_vcov
  full <- state$full
  selected <- unique(unlist(parameters, use.names = FALSE))
  table_parameters <- parameters
  if(!compact && deterministic) {
    table_parameters <- .multistep_table_parameters(fit, parameters)
  }
  table_labels <- unique(unlist(table_parameters, use.names = FALSE))
  needed <- union(selected, table_labels)
  if(!is.null(state$reported) && all(needed %in% rownames(state$reported))) {
    V <- state$reported[needed, needed, drop = FALSE]
  } else if(all(needed %in% rownames(joint))) {
    V <- joint[needed, needed, drop = FALSE]
  } else {
    if(is.null(full)) full <- .staged_full_model(fit)
    inputs <- full@modelInfo$parameters_labels
    # Only the requested rows need covariance. The full graph can contain
    # thousands of response-pattern probabilities and log likelihoods.
    J <- jacobian(full, parameters = union(needed, inputs))
    J <- as.matrix(J[needed, inputs, drop = FALSE])
    V <- tcrossprod(J %*% joint[inputs, inputs, drop = FALSE], J)
  }
  reported <- if(identical(selected, needed)) V else V[selected, selected, drop = FALSE]
  se <- standard_errors_from_vcov(reported)
  out <- list(vcov = reported, se = se, H = state$H, B = state$B, C = state$C,
              joint_vcov = joint, type = if(deterministic) "multistep" else type,
              requested_type = type, sample_se = fit@dataList$se_type)
  if(compact) return(out)

  est <- fill_in(table_parameters, fit@Optim$transparameters, miss = NA)
  out$table_se <- fill_in(table_parameters, standard_errors_from_vcov(V), miss = NA)
  out$table <- combine_est_se(est, out$table_se, digits = digits)
  out$VCOV <- reported
  previous <- rownames(state$C)
  out$A <- joint[previous, previous, drop = FALSE]
  if(deterministic) {
    labels <- fit@modelInfo$parameters_labels
    out$free_VCOV <- joint[labels, labels, drop = FALSE]
    out$steps <- state$steps
  }
  out
}

.staged_information <- function(fit, type = "information") {
  state <- .staged_uncertainty(fit, type)
  labels <- fit@modelInfo$parameters_labels
  V <- state$joint_vcov[labels, labels, drop = FALSE]
  list(H = state$H, B = state$B, C = state$C, VCOV = V,
       se = standard_errors_from_vcov(V), joint_vcov = state$joint_vcov,
       type = if(inherits(fit, "multistep")) "multistep" else type,
       sample_se = fit@dataList$se_type)
}

#### Reconstruct an unrestricted version of one estimation stage ####

unrestricted_model_multistage <- function(fit) {

  args <- fit@dataList$args

  if(is.null(args) || !is.list(args)) {
    stop("The original fitting arguments are missing from dataList$args.")
  }

  if("model" %in% names(args)) {
    args$model <- remove_previous_models_multistage(args$model)
  }

  #### Fitting function ####

  if(inherits(fit, "llca")) {

    fit_function <- lca

  } else if(inherits(fit, "lcfa")) {

    fit_function <- lcfa

  } else {

    fit_function <- tryCatch(
      eval(fit@call[[1L]], envir = parent.frame()),
      error = function(e) NULL
    )

    if(!is.function(fit_function)) {
      stop("Could not identify the fitting function used to create this latent object.")
    }

  }

  function_args <- names(formals(fit_function))

  if(!("do.fit" %in% function_args)) {
    stop("The fitting function does not provide a do.fit argument required to reconstruct the unrestricted model.")
  }

  args$do.fit <- FALSE
  if("control" %in% function_args) args$control <- .se_rebuild_control(args$control, fit)
  args$start <- NULL

  if("adjustment" %in% function_args) {
    args$adjustment <- "none"
  }

  if("se" %in% function_args) {
    args$se <- FALSE
  }

  if("verbose" %in% function_args) {
    args$verbose <- FALSE
  }

  if("message" %in% function_args) {
    args$message <- FALSE
  }

  result <- do.call(fit_function, args)

  if(!inherits(result, "latent")) {
    stop("The unrestricted model is not a latent object.")
  }

  #### Post-estimation estimator ####

  # An unfitted EM LCA object still contains the EM estimator. Hessians used for
  # multistage inference must be evaluated with the observed-data likelihood.
  if(inherits(result, "llca") &&
     length(result@modelInfo$control_estimator) > 0L) {
    result@modelInfo$control_estimator[[1L]]$estimator <- "lca"
  }

  #### Insert fitted parameter values ####

  parameters <- fit@Optim$transparameters[
    result@modelInfo$parameters_labels
  ]

  transparameters <- fit@Optim$transparameters[
    result@modelInfo$transparameters_labels
  ]

  if(anyNA(parameters)) {

    missing <- result@modelInfo$parameters_labels[is.na(parameters)]

    stop("The unrestricted model contains free parameter(s) that are not present ",
         "in the fitted multistage model: ",
         paste(missing, collapse = ", "))

  }

  if(anyNA(transparameters)) {

    missing <- result@modelInfo$transparameters_labels[is.na(transparameters)]

    stop("The unrestricted model contains transformed parameter(s) that are not ",
         "present in the fitted multistage model: ",
         paste(missing, collapse = ", "))

  }

  result@Optim$parameters <- parameters
  result@Optim$transparameters <- transparameters

  #### Result ####

  return(result)

}

.se_rebuild_control <- function(control, fit) {
  # Derivatives are evaluated at the fitted estimates. No random starts are needed.
  control$rstarts <- control$cores <- 1L
  control$start <- NULL
  control$fitted_start <- fit@transformed_pars
  control
}

#### Remove previous fitted models from the model argument ####

remove_previous_models_multistage <- function(model) {

  if(is.null(model)) {

    result <- NULL

  } else if(inherits(model, "latent")) {

    result <- NULL

  } else if(is.list(model)) {

    keep <- !vapply(model,
                    FUN = \(x) inherits(x, "latent"),
                    FUN.VALUE = logical(1L))

    result <- model[keep]

    if(length(result) == 0L) {
      result <- NULL
    }

  } else {

    result <- model

  }

  #### Result ####

  return(result)

}
