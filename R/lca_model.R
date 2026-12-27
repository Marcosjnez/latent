# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) {
  npatterns <- pattern_names <- trajectory_weights <- NULL
  parameters <- transparameters <- init_param <- trans2param <- NULL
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
