# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026
#'
#' Standard Errors for Multistep Latent Models
#'
#' Compute standard errors for deterministic multistep estimators by propagating
#' the joint variance-covariance matrix of parameters estimated in previous
#' steps.
#'
#' @param fit A fitted object inheriting from class \code{"multistep"}.
#' @param type Optional compatibility argument. If supplied, it is validated but
#'   does not replace the sample-statistic covariance method selected when the
#'   multistep object was fitted.
#' @param parameters Optional parameter specification identifying the parameters
#'   or transformed parameters for which standard errors should be returned. If
#'   \code{NULL}, the parameter structures of the top-level model are used.
#' @param digits Non-negative integer specifying the number of decimal places
#'   used in formatted parameter tables. If \code{NULL}, values are not rounded.
#' @param ... Additional arguments reserved for future multistep methods.
#'
#' @details
#' A multistep estimator is deterministic conditional on the parameter estimates
#' passed from preceding steps. Consequently, no inverse-Hessian variance is
#' added for the new step.
#' A saved joint covariance from an earlier fit is reused, including its
#' cross-covariances. Additional source covariance blocks are matched by
#' parameter label. Separate blocks are treated as uncorrelated unless a
#' joint block supplies their cross-covariances.
#'
#' Let \eqn{A} be the joint variance-covariance matrix of parameters estimated
#' in all preceding steps, \eqn{P_2} the inverse-Hessian operator for parameters
#' estimated in the current step, and \eqn{C} the cross-Hessian between
#' preceding and current parameters in the corresponding unrestricted model.
#' The covariance matrix is enlarged at every step as
#' \deqn{
#' V =
#' \begin{pmatrix}
#' A & -A C P_2 \\
#' -P_2^\top C^\top A &
#' P_2 C^\top A C P_2^\top
#' \end{pmatrix}.
#' }{V(previous, previous) = A; V(previous, current) = -A C P2;
#' V(current, current) = P2 C' A C P2'.}
#'
#' By default, \eqn{P_2=H_2^{-1}}. If the current-step control contains
#' \code{se_method = "KKT"} and active equality constraints are available,
#' \eqn{P_2} is the parameter block of the inverse KKT matrix.
#' With \code{se_method = "RH"}, the inverse in tangent coordinates is mapped
#' back to the free-coordinate layout.
#'
#' The reported covariance is taken from a saved matching block or obtained
#' by applying the Jacobian of the requested outputs to the joint covariance.
#'
#' For fitted rotation models, the requested \code{table} and \code{table_se}
#' retain the complete estimate structure: rotated loadings, factor
#' covariances, and factor means followed by the source model's remaining
#' parameter blocks, including \code{theta} and \code{nu}. The returned
#' \code{se} and \code{VCOV} components still correspond to the parameters
#' requested by the caller.
#'
#' @return A list containing parameter tables, standard errors, the selected
#'   variance-covariance matrix, the final joint variance-covariance matrix, and
#'   the Hessian and cross-derivative matrices used in the final step.
#'
#' @examples
#' set.seed(1010)
#' items <- HolzingerSwineford1939[paste0("x", 1:6)]
#' fit <- lefa(data = items, nfactors = 2L, estimator = "uls",
#'             meanstructure = FALSE, std.ov = TRUE, std.lv = TRUE,
#'             rotation = "oblimin", projection = "oblq",
#'             control.rotation = list(se_method = "KKT", rstarts = 1L),
#'             se = TRUE)
#' result <- se(fit)
#' head(result$se)
#' dim(result$joint_vcov)  # Includes extraction and rotation coordinates
#'
#' @param x Fitted model or collection of fitted models passed to the method.
#' @method se multistep
#' @export
se.multistep <- function(x, type = NULL, parameters = NULL,
                         digits = 4L, ..., fit = x) {
  if(!missing(fit) && !missing(x)) return(.match_legacy_model("fit"))

  #### Check inputs ####

  if(!inherits(fit, "multistep")) {
    stop("fit must inherit from class 'multistep'.")
  }

  if(length(fit@Optim$transparameters) == 0L) {
    stop("The multistep object has not been fitted.")
  }

  if(!is.null(type)) {
    type <- match.arg(tolower(type),
                      c("standard", "information", "robust"))
  }

  if(is.null(parameters)) {

    parameters <- fit@modelInfo$trans[names(fit@modelInfo$param)]

  } else {

    selected_parameters <- unique(unlist(parameters))

    if(!all(selected_parameters %in%
            fit@modelInfo$transparameters_labels)) {
      stop("Unknown parameters.")
    }

  }

  if(!is.null(digits) &&
     (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
      digits < 0L || digits != as.integer(digits))) {
    stop("digits must be NULL or a non-negative integer.")
  }

  .staged_se(fit, type, parameters, digits, isTRUE(list(...)$.compact))
}

#### Add unrotated source blocks to a complete rotation table ####

.multistep_table_parameters <- function(fit, parameters) {
  table_parameters <- parameters
  rotation_source <- fit@extra$efa

  if(identical(fit@dataList$source, "lcfa") &&
     inherits(rotation_source, "lcfa")) {

    data_param <- fit@modelInfo$data_param
    rotated_blocks <- unique(c(data_param$lambda_group,
                               data_param$psi_group,
                               data_param$alpha_group))
    rotated_blocks <- intersect(rotated_blocks,
                                names(fit@modelInfo$trans))

    rotated_parameters <- fit@modelInfo$trans[rotated_blocks]
    requested_labels <- unique(unlist(parameters))
    rotated_labels <- unique(unlist(rotated_parameters))

    complete_rotation_table <-
      length(requested_labels) == length(rotated_labels) &&
      setequal(requested_labels, rotated_labels)

    if(complete_rotation_table) {

      source_data_param <- rotation_source@dataList$data_param
      source_blocks <- unique(c(source_data_param$lambda_group,
                                source_data_param$alpha_group,
                                source_data_param$theta_group,
                                source_data_param$psi_group,
                                source_data_param$nu_group,
                                source_data_param$kappa_group,
                                source_data_param$delta_group))
      source_blocks <- intersect(source_blocks,
                                 names(fit@modelInfo$trans))

      unrotated_blocks <- unique(c(source_data_param$lambda_group,
                                   source_data_param$psi_group,
                                   source_data_param$alpha_group))
      source_blocks <- setdiff(source_blocks, unrotated_blocks)

      table_blocks <- unique(c(rotated_blocks, source_blocks))
      table_parameters <- fit@modelInfo$trans[table_blocks]

    }

  }

  table_parameters
}

# Explicit concrete-class method to make S3 dispatch deterministic for S4
# multiple inheritance.
#'
#' @rdname se.multistep
#' @method se multistep_lcfa
#' @export
se.multistep_lcfa <- function(x, ..., fit = x) {
  if(!missing(fit) && !missing(x)) return(.match_legacy_model("fit"))

  result <- se.multistep(fit, ...)

  #### Result ####

  return(result)

}

#### Initial covariance of preceding fitted models ####

initial_vcov_multistep <- function(stage, parameters, previous = NULL, parent = NULL) {

  result <- matrix(0,
                   nrow = length(parameters),
                   ncol = length(parameters),
                   dimnames = list(parameters, parameters))

  if(length(parameters) == 0L) {

    #### Result ####

    return(result)

  }

  supplied <- matrix(FALSE, length(parameters), length(parameters),
                     dimnames = list(parameters, parameters))

  # A larger joint block can supply cross-covariances between smaller
  # blocks. Only entries already supplied need to agree.
  add_block <- function(block) {
    if(is.null(block)) return(invisible(NULL))
    labels <- intersect(parameters, rownames(block))
    if(!length(labels)) return(invisible(NULL))
    if(!all(labels %in% colnames(block))) stop("A preceding covariance has inconsistent labels.")
    block <- as.matrix(block[labels, labels, drop = FALSE])
    overlap <- supplied[labels, labels, drop = FALSE]
    if(any(overlap) && !isTRUE(all.equal(result[labels, labels, drop = FALSE][overlap],
                                         block[overlap], tolerance = sqrt(.Machine$double.eps)))) {
      stop("Preceding models supply incompatible covariance information for: ",
           paste(labels, collapse = ", "))
    }
    result[labels, labels] <<- block
    supplied[labels, labels] <<- TRUE
    invisible(NULL)
  }

  add_block(previous)
  sources <- stage@extra
  if(!is.null(parent)) {
    # The parent's joint covariance already accounts for all of its ancestors.
    sources <- Filter(function(x) !inherits(x, "latent") ||
      !(identical(x, parent) || is_ancestor_multistep(parent, x)), sources)
  }
  for(model in collect_latent_models_multistep(sources)) {
    labels <- model@modelInfo$step_labels
    if(is.null(labels)) labels <- model@modelInfo$parameters_labels
    if(length(intersect(parameters, labels))) add_block(stored_vcov_multistep(model))
  }
  for(block in sample_vcov_blocks_multistep(stage)) add_block(block)

  assigned <- setNames(diag(supplied), parameters)
  missing <- names(assigned)[!assigned]

  if(length(missing) > 0L) {
    stop("No preceding-step covariance matrix was found for parameter(s): ",
         paste(missing, collapse = ", "))
  }

  result <- (result+t(result))/2

  #### Result ####

  return(result)

}

#### Retrieve a stored covariance matrix ####

stored_vcov_multistep <- function(fit) {

  if(!isTRUE(fit@modelInfo$propagate_uncertainty)) {
    stop("The preceding object is not marked for uncertainty propagation.")
  }

  labels <- fit@modelInfo$step_labels

  if(is.null(labels)) {
    labels <- fit@modelInfo$parameters_labels
  }

  VCOV <- .fit_native_vcov(fit)
  if(is.null(VCOV) || !all(labels %in% rownames(VCOV))) {
    VCOV <- .fit_uncertainty(fit)$vcov
  }

  if(is.null(VCOV)) {
    VCOV <- information(fit)$VCOV
  }

  if(!is.matrix(VCOV)) {
    VCOV <- as.matrix(VCOV)
  }

  if(nrow(VCOV) != ncol(VCOV) ||
     !isSymmetric(VCOV) ||
     any(!is.finite(VCOV))) {
    stop("A preceding latent object contains an invalid VCOV matrix.")
  }

  if(!is.null(rownames(VCOV)) || !is.null(colnames(VCOV))) {

    if(is.null(rownames(VCOV)) || is.null(colnames(VCOV)) ||
       !all(labels %in% rownames(VCOV)) ||
       !all(labels %in% colnames(VCOV))) {
      stop("The names of a preceding VCOV matrix do not match its ",
           "parameter labels.")
    }

    VCOV <- VCOV[labels, labels, drop = FALSE]

  }

  rownames(VCOV) <- colnames(VCOV) <- labels
  VCOV <- (VCOV+t(VCOV))/2

  #### Result ####

  return(VCOV)

}

#### Sample-statistic covariance blocks stored in an lcfa object ####

sample_vcov_blocks_multistep <- function(fit) {

  if(!inherits(fit, "lcfa") ||
     is.null(fit@dataList$data_param)) {

    #### Result ####

    return(list())

  }

  data_param <- fit@dataList$data_param
  blocks <- list()

  if(isTRUE(fit@modelInfo$control_optimizer$meanstructure)) {
    blocks <- c(blocks,
                flatten_matrix_list_multistep(data_param$VCOV_means))
  }

  blocks <- c(blocks,
              flatten_matrix_list_multistep(data_param$VCOV_cov))

  #### Result ####

  return(blocks)

}

flatten_matrix_list_multistep <- function(x) {

  if(is.matrix(x)) {

    result <- list(x)

  } else if(is.list(x)) {

    result <- unlist(lapply(x, flatten_matrix_list_multistep),
                     recursive = FALSE)

  } else {

    result <- list()

  }

  #### Result ####

  return(result)

}

#### Collect leaf latent objects ####

collect_latent_models_multistep <- function(objects) {

  result <- list()

  visit <- function(object) {

    if(!inherits(object, "latent")) {
      return(invisible(NULL))
    }

    propagate <- isTRUE(object@modelInfo$propagate_uncertainty)

    if(propagate) {

      result[[length(result)+1L]] <<- object
      return(invisible(NULL))

    }

    children <- object@extra[
      vapply(object@extra,
             FUN = \(x) inherits(x, "latent"),
             FUN.VALUE = logical(1L))
    ]

    for(child in children) {
      visit(child)
    }

    return(invisible(NULL))

  }

  for(object in objects) {
    visit(object)
  }

  result <- unique_latent_models_multistep(result)

  #### Result ####

  return(result)

}

immediate_previous_model_multistep <- function(models) {

  if(length(models) == 1L) {

    #### Result ####

    return(models[[1L]])

  }

  candidate <- logical(length(models))

  for(i in seq_along(models)) {

    candidate[i] <- TRUE

    for(j in seq_along(models)) {

      if(i == j) {
        next
      }

      if(!is_ancestor_multistep(models[[i]], models[[j]])) {
        candidate[i] <- FALSE
        break
      }

    }

  }

  if(sum(candidate) != 1L) {
    stop("The extra slot contains more than one independent previous model. ",
         "A unique sequential path is required.")
  }

  result <- models[[which(candidate)]]

  #### Result ####

  return(result)

}

is_ancestor_multistep <- function(fit, ancestor) {

  queue <- list(fit)
  visited <- list()
  result <- FALSE

  while(length(queue) > 0L) {

    current <- queue[[1L]]
    queue <- queue[-1L]

    already_visited <- length(visited) > 0L &&
      any(vapply(visited,
                 FUN = \(x) identical(x, current),
                 FUN.VALUE = logical(1L)))

    if(already_visited) {
      next
    }

    visited[[length(visited)+1L]] <- current

    previous <- current@extra[
      vapply(current@extra,
             FUN = \(x) inherits(x, "latent"),
             FUN.VALUE = logical(1L))
    ]

    if(any(vapply(previous,
                  FUN = \(x) identical(x, ancestor),
                  FUN.VALUE = logical(1L)))) {
      result <- TRUE
      break
    }

    queue <- c(queue, previous)

  }

  #### Result ####

  return(result)

}

unique_latent_models_multistep <- function(models) {

  result <- list()

  for(model in models) {

    duplicated <- length(result) > 0L &&
      any(vapply(result,
                 FUN = \(x) identical(x, model),
                 FUN.VALUE = logical(1L)))

    if(!duplicated) {
      result[[length(result)+1L]] <- model
    }

  }

  #### Result ####

  return(result)

}

#### Reconstruct an unrestricted model ####

unrestricted_model_multistep <- function(fit) {

  if(inherits(fit, "lcfa")) {

    result <- unrestricted_lcfa_multistep(fit)

    #### Result ####

    return(result)

  }

  args <- fit@dataList$args

  if(is.null(args) || !is.list(args)) {

    call_args <- as.list(fit@call)[-1L]

    args <- tryCatch(
      lapply(call_args, eval, envir = parent.frame()),
      error = function(e) NULL
    )

  }

  if(is.null(args) || !is.list(args)) {
    stop("The original fitting arguments are missing. Store them in ",
         "dataList$args when creating a multistep object.")
  }

  if("model" %in% names(args)) {
    args$model <- remove_previous_models_multistep(args$model)
  }

  fit_name <- tail(as.character(fit@call[[1L]]), 1L)
  fit_function <- get0(fit_name, mode = "function", inherits = TRUE)

  if(is.null(fit_function)) {
    stop("Could not identify the fitting function used to create this object.")
  }

  function_args <- names(formals(fit_function))

  if(!("do.fit" %in% function_args)) {
    stop("The fitting function does not provide the do.fit argument required ",
         "to reconstruct an unrestricted model.")
  }

  args$do.fit <- FALSE
  if("control" %in% function_args) args$control <- .se_rebuild_control(args$control, fit)
  if("start" %in% function_args) args$start <- NULL

  if("se" %in% function_args) {
    args$se <- FALSE
  }

  if("adjustment" %in% function_args) {
    args$adjustment <- "none"
  }

  if("message" %in% function_args) {
    args$message <- FALSE
  }

  if("verbose" %in% function_args) {
    args$verbose <- FALSE
  }

  result <- do.call(fit_function, args)

  if(!inherits(result, "latent")) {
    stop("The unrestricted model is not a latent object.")
  }

  result <- insert_multistep_estimates(result, fit)

  #### Result ####

  return(result)

}

unrestricted_lcfa_multistep <- function(fit) {

  dataList <- fit@dataList
  control_free <- .se_rebuild_control(fit@modelInfo$control_optimizer, fit)

  control_free$free_taus <- TRUE
  control_free$free_S <- TRUE
  control_free$free_M <- TRUE

  full_model <- create_lcfa_model(dataList = dataList,
                                  model = dataList$model,
                                  control = control_free)

  modelInfo <- create_lcfa_modelInfo(dataList = dataList,
                                     full_model = full_model,
                                     control = control_free)

  Optim <- fit@Optim
  Optim$start <- 1L
  Optim$parameters <-
    fit@Optim$transparameters[modelInfo$parameters_labels]
  Optim$transparameters <-
    fit@Optim$transparameters[modelInfo$transparameters_labels]

  if(anyNA(Optim$parameters) || anyNA(Optim$transparameters)) {
    stop("The unrestricted lcfa model contains parameters that could not be ",
         "matched to the fitted multistep object.")
  }

  transformed_pars <- fill_in(modelInfo$trans,
                              Optim$transparameters)
  parameters <- transformed_pars[names(modelInfo$param)]

  result <- new("lcfa",
                version          = fit@version,
                call             = fit@call,
                timing           = fit@timing,
                dataList         = dataList,
                modelInfo        = modelInfo,
                Optim            = Optim,
                parameters       = parameters,
                transformed_pars = transformed_pars,
                extra            = list())

  #### Result ####

  return(result)

}

insert_multistep_estimates <- function(result, fit) {

  parameters <- fit@Optim$transparameters[
    result@modelInfo$parameters_labels
  ]

  transparameters <- fit@Optim$transparameters[
    result@modelInfo$transparameters_labels
  ]

  if(anyNA(parameters)) {

    missing <- result@modelInfo$parameters_labels[is.na(parameters)]

    stop("The unrestricted model contains free parameter(s) that are not ",
         "present in the fitted multistep model: ",
         paste(missing, collapse = ", "))

  }

  if(anyNA(transparameters)) {

    missing <- result@modelInfo$transparameters_labels[is.na(transparameters)]

    stop("The unrestricted model contains transformed parameter(s) that are ",
         "not present in the fitted multistep model: ",
         paste(missing, collapse = ", "))

  }

  result@Optim$parameters <- parameters
  result@Optim$transparameters <- transparameters
  result@transformed_pars <- fill_in(result@modelInfo$trans,
                                     transparameters)
  result@parameters <-
    result@transformed_pars[names(result@modelInfo$param)]

  #### Result ####

  return(result)

}

remove_previous_models_multistep <- function(model) {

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
