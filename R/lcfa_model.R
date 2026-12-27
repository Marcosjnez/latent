# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) {
  parameters <- transparameters <- init_param <- trans2param <- nparam <- NULL
  chol_blocks <- structural_group <- model_group <- NULL
  raw_cov_group <- raw_slopes_group <- slopes_group <- NULL
}

#### Function to create the model ####

create_lcfa_model <- function(dataList, model = NULL, control, start = control[["start"]]) {

  #### Parameters from the sample statistics ####

  data_param <- create_lcfa_data_param(dataList = dataList,
                                       control = control)

  #### Model for the transformed parameters ####

  trans <- model_lcfa(dataList = dataList,
                      data_param = data_param,
                      control = control)

  #### Model for the parameters ####

  constraints <- constraints_lcfa(dataList = dataList,
                                  data_param = data_param,
                                  trans = trans,
                                  control = control)

  param <- constraints$param
  trans <- constraints$trans

  #### Create the initial values for the parameters ####

  init_param <- start_lcfa(dataList = dataList,
                           data_param = data_param,
                           param = param,
                           trans = trans,
                           fixed = constraints$fixed,
                           fixed_values_list = constraints$fixed_values_list,
                           control = control)

  #### Custom initial values ####

  start <- .lcfa_cholesky_starts(start, data_param$chol_blocks)
  init_param <- custom_init_param(start, init_param)

  #### Result ####

  result <- list(param = param,
                 trans = trans,
                 init_param = init_param,
                 data_param = data_param,
                 control = control)

  return(result)

}

#### Function to create the modelInfo ####

create_lcfa_modelInfo <- function(dataList, full_model, control) {

  list2env(full_model, envir = environment())

  #### Manifolds ####

  control_manifold <- manifolds_lcfa(dataList = dataList,
                                     data_param = data_param,
                                     param = param,
                                     control = control)

  #### Transformations ####

  control_transform <- transformations_lcfa(dataList = dataList,
                                             data_param = data_param,
                                             trans = trans,
                                             control = control)

  #### Estimators ####

  control_estimator <- estimators_lcfa(dataList = dataList,
                                       data_param = data_param,
                                       trans = trans,
                                       control = control)

  #### Pass the initial values to vectors ####

  inits <- create_init(trans, param, init_param,
                       control_transform = control_transform, control)
  list2env(inits, envir = environment())

  #### Set up the optimizer ####

  control_optimizer <- control
  control_optimizer$parameters <- parameters
  control_optimizer$transparameters <- transparameters
  control_optimizer$init_param <- init_param
  control_optimizer$transparam2param <- trans2param-1L

  #### Effective number of parameters ####

  lambda_constraints <- if(control$orth.lambda) {
    as.integer(sum(vapply(dataList$nfactors,
                          FUN = \(q) q*(q-1L)/2L,
                          FUN.VALUE = numeric(1L))))
  } else {
    0L
  }

  effective_nparam <- nparam-lambda_constraints

  #### Collect all the model information ####

  modelInfo <- list(param = param,
                    trans = trans,
                    nparam = effective_nparam,
                    ambient_nparam = nparam,
                    lambda_constraints = lambda_constraints,
                    ntrans = ntrans,
                    parameters_labels = parameters_labels,
                    transparameters_labels = transparameters_labels,
                    dof = sum(unlist(dataList$npatterns))-effective_nparam,
                    control_manifold = control_manifold,
                    control_transform = control_transform,
                    control_estimator = control_estimator,
                    control_optimizer = control_optimizer)

  #### Result ####

  return(modelInfo)

}

model_lcfa <- function(dataList, data_param, control) {

  list2env(data_param, envir = environment())

  list_struct <- list()
  k <- 1L

  for(i in seq_len(dataList$ngroups)) {

    p <- dataList$nitems[[i]]
    q <- dataList$nfactors[[i]]
    items <- dataList$item_label[[i]]
    factors <- dataList$factor_label[[i]]

    list_struct[[k]] <- list(name = lambda_group[i],
                             type = "matrix",
                             dim = c(p, q),
                             rownames = items,
                             colnames = factors)
    k <- k+1L

    list_struct[[k]] <- list(name = alpha_group[i],
                             type = "matrix",
                             dim = c(q, 1L),
                             rownames = factors,
                             colnames = "intrcp")
    k <- k+1L

    list_struct[[k]] <- list(name = latent_means_group[i],
                             type = "matrix",
                             dim = c(q, 1L),
                             rownames = factors,
                             colnames = "mean")
    k <- k+1L

    if(isTRUE(dataList$conditional_x)) {
      predictors <- dataList$x_names[[i]]
      nx <- length(predictors)
      list_struct[[k]] <- list(name = Gamma_group[i], type = "matrix",
                               dim = c(q, nx), rownames = factors,
                               colnames = predictors)
      k <- k+1L
      if(structural_group[i]) {
        list_struct[[k]] <- list(name = latent_slopes_group[i], type = "matrix",
                                 dim = c(q, nx), rownames = factors,
                                 colnames = predictors)
        k <- k+1L
      }
      list_struct[[k]] <- list(name = slopes_group[i], type = "matrix",
                               dim = c(p, nx), rownames = items,
                               colnames = predictors)
      k <- k+1L
      if(raw_slopes_group[i] != slopes_group[i]) {
        list_struct[[k]] <- list_struct[[k-1L]]
        list_struct[[k]]$name <- raw_slopes_group[i]
        k <- k+1L
      }
      if(!is.null(dataList$dwls_x)) {
        observed <- dataList$dwls_x[[i]]$observed
        list_struct[[k]] <- list(name = observed_group[i], type = "vector",
                                 dim = length(observed), rownames = names(observed))
        k <- k+1L
      }
    }

    if(structural_group[i]) {

      list_struct[[k]] <- list(name = B_group[i],
                               type = "matrix",
                               dim = c(q, q),
                               rownames = factors,
                               colnames = factors)
      k <- k+1L

      list_struct[[k]] <- list(name = A_group[i],
                               type = "matrix",
                               dim = c(q, q),
                               rownames = factors,
                               colnames = factors)
      k <- k+1L

    }

    if(dataList$positive) {

      for(nm in c(xtheta_group[i], xpsi_group[i])) {
        block <- chol_blocks[[nm]]
        if(!length(block$positions)) next
        list_struct[[k]] <- list(name = nm, type = "vector",
                                 dim = length(block$input_labels),
                                 labels = block$input_labels)
        k <- k+1L
      }

    }

    list_struct[[k]] <- list(name = theta_group[i],
                             type = "matrix",
                             dim = c(p, p),
                             rownames = items,
                             colnames = items,
                             symmetric = TRUE)
    k <- k+1L

    if(!dataList$positive && !control$deltaparam) {

      list_struct[[k]] <- list(name = sqrtvars_group[i],
                               type = "vector",
                               dim = p,
                               rownames = items)
      k <- k+1L

    }

    list_struct[[k]] <- list(name = psi_group[i],
                             type = "matrix",
                             dim = c(q, q),
                             rownames = factors,
                             colnames = factors,
                             symmetric = TRUE)
    k <- k+1L

    list_struct[[k]] <- list(name = latent_cov_group[i],
                             type = "matrix",
                             dim = c(q, q),
                             rownames = factors,
                             colnames = factors,
                             symmetric = TRUE)
    k <- k+1L

    list_struct[[k]] <- list(name = model_group[i],
                             type = "matrix",
                             dim = c(p, p),
                             rownames = items,
                             colnames = items,
                             symmetric = TRUE)
    k <- k+1L

    if(raw_cov_group[i] != model_group[i]) {
      list_struct[[k]] <- list_struct[[k-1L]]
      list_struct[[k]]$name <- raw_cov_group[i]
      k <- k+1L
    }

    list_struct[[k]] <- list(name = nu_group[i],
                             type = "matrix",
                             dim = c(p, 1L),
                             rownames = items,
                             colnames = "intrcp")
    k <- k+1L

    list_struct[[k]] <- list(name = meanshat_group[i],
                             type = "matrix",
                             dim = c(p, 1L),
                             rownames = items,
                             colnames = "mean")
    k <- k+1L

    if(.lcfa_has_thresholds(dataList)) {

      tau <- dataList$model[[i]]$tau

      list_struct[[k]] <- list(name = kappa_group[i],
                               type = "matrix",
                               dim = dim(tau),
                               rownames = rownames(tau),
                               colnames = colnames(tau))
      k <- k+1L

      list_struct[[k]] <- list(name = tauhat_group[i],
                               type = "matrix",
                               dim = dim(tau),
                               rownames = rownames(tau),
                               colnames = colnames(tau))
      k <- k+1L

    }

    if(control$deltaparam) {

      list_struct[[k]] <- list(name = delta_group[i],
                               type = "matrix",
                               dim = c(p, 1L),
                               rownames = items,
                               colnames = "latent.var")
      k <- k+1L

    }

  }

  trans <- create_parameters(list_struct)
  trans <- c(trans, unlist(means_params_labels, recursive = FALSE))
  trans <- c(trans, unlist(cov_params_labels, recursive = FALSE))

  #### Result ####

  return(trans)

}
