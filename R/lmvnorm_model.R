# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 05/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) parameters <- transparameters <- init_param <- trans2param <- NULL

#### Function to create the model ####

create_lmvnorm_model <- function(dataList, control) {

  data_param <- create_lmvnorm_data_param(dataList = dataList)

  #### Model for the transformed parameters ####

  trans <- model_lmvnorm(dataList = dataList,
                         data_param = data_param)

  #### Model for the parameters ####

  param <- constraints_lmvnorm(dataList = dataList,
                               data_param = data_param,
                               trans = trans)

  #### Create the initial values for the parameters ####

  init_param <- start_lmvnorm(dataList = dataList,
                              data_param = data_param,
                              trans = trans,
                              control = control)

  #### Custom initial values ####

  init_param <- custom_init_param(control$start, init_param)

  #### Result ####

  result <- list(param = param,
                 trans = trans,
                 init_param = init_param,
                 data_param = data_param)

  return(result)

}

create_lmvnorm_data_param <- function(dataList) {

  if(dataList$ngroups < 2L) {
    suffix <- ""
  } else {
    suffix <- paste0(".", dataList$group_label)
  }

  pattern_means_group <- vector("list", length = dataList$ngroups)
  pattern_S_group <- vector("list", length = dataList$ngroups)

  for(i in seq_len(dataList$ngroups)) {

    pattern_id <- seq_along(dataList$patterns[[i]])
    pattern_means_group[[i]] <-
      paste0("means", suffix[i], ".pattern", pattern_id)
    pattern_S_group[[i]] <-
      paste0("S", suffix[i], ".pattern", pattern_id)

  }

  #### Result ####

  result <- list(means_group = paste0("means", suffix),
                 S_group = paste0("S", suffix),
                 pattern_means_group = pattern_means_group,
                 pattern_S_group = pattern_S_group)

  return(result)

}

model_lmvnorm <- function(dataList, data_param) {

  list2env(data_param, envir = environment())

  list_struct <- list()
  k <- 1L

  for(i in seq_len(dataList$ngroups)) {

    items <- dataList$item_names[[i]]
    p <- length(items)

    list_struct[[k]] <- list(name = means_group[i],
                             type = "matrix",
                             dim = c(p, 1L),
                             rownames = items,
                             colnames = "intrcpt")
    k <- k+1L

    list_struct[[k]] <- list(name = S_group[i],
                             type = "matrix",
                             dim = c(p, p),
                             rownames = items,
                             colnames = items,
                             symmetric = TRUE)
    k <- k+1L

    for(j in seq_along(dataList$patterns[[i]])) {

      items_pattern <- dataList$patterns[[i]][[j]]$observed_names
      p_pattern <- length(items_pattern)

      list_struct[[k]] <- list(name = pattern_means_group[[i]][j],
                               type = "matrix",
                               dim = c(p_pattern, 1L),
                               rownames = items_pattern,
                               colnames = "intrcpt")
      k <- k+1L

      list_struct[[k]] <- list(name = pattern_S_group[[i]][j],
                               type = "matrix",
                               dim = c(p_pattern, p_pattern),
                               rownames = items_pattern,
                               colnames = items_pattern,
                               symmetric = TRUE)
      k <- k+1L

    }

  }

  #### Result ####

  result <- create_parameters(list_struct)

  return(result)

}

constraints_lmvnorm <- function(dataList, data_param, trans) {

  list2env(data_param, envir = environment())

  param <- trans

  for(i in seq_len(dataList$ngroups)) {

    for(j in seq_along(dataList$patterns[[i]])) {

      pattern <- dataList$patterns[[i]][[j]]

      means <- matrix(pattern$means,
                      ncol = 1L,
                      dimnames = dimnames(
                        trans[[pattern_means_group[[i]][j]]]
                      ))

      S <- pattern$covariance
      dimnames(S) <- dimnames(trans[[pattern_S_group[[i]][j]]])

      param[[pattern_means_group[[i]][j]]] <- means
      param[[pattern_S_group[[i]][j]]] <- S

    }

  }

  #### Result ####

  return(param)

}

start_lmvnorm <- function(dataList, data_param, trans, control) {

  list2env(data_param, envir = environment())

  init_param <- vector("list", length = control$rstarts)

  for(rs in seq_len(control$rstarts)) {

    init_param[[rs]] <- list()

    for(i in seq_len(dataList$ngroups)) {

      means <- matrix(dataList$initial_means[[i]],
                      ncol = 1L,
                      dimnames = dimnames(trans[[means_group[i]]]))

      S <- dataList$initial_covariance[[i]]
      dimnames(S) <- dimnames(trans[[S_group[i]]])

      init_param[[rs]][[means_group[i]]] <- means
      init_param[[rs]][[S_group[i]]] <- S

    }

  }

  #### Result ####

  return(init_param)

}

#### Function to create the modelInfo ####

create_lmvnorm_modelInfo <- function(dataList, full_model, control) {

  list2env(full_model, envir = environment())

  #### Manifolds ####

  manifolds <- manifolds_lmvnorm(dataList = dataList,
                                 data_param = data_param)

  control_manifold <- create_manifolds(manifolds = manifolds,
                                       structures = param)

  #### Transformations ####

  transforms <- transformations_lmvnorm()

  control_transform <- create_transforms(transforms = transforms,
                                         structures = trans)

  #### Estimators ####

  estimators <- estimators_lmvnorm(dataList = dataList,
                                   data_param = data_param,
                                   trans = trans)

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
                    moment_estimator = "lmvnorm",
                    trans = trans,
                    nparam = nparam,
                    ntrans = ntrans,
                    parameters_labels = parameters_labels,
                    transparameters_labels = transparameters_labels,
                    step_labels = parameters_labels,
                    propagate_uncertainty = TRUE,
                    dof = 0L,
                    data_param = data_param,
                    control_manifold = control_manifold,
                    control_transform = control_transform,
                    control_estimator = control_estimator,
                    control_optimizer = control_optimizer)

  return(modelInfo)

}

manifolds_lmvnorm <- function(dataList, data_param) {

  list2env(data_param, envir = environment())

  manifolds <- list()
  k <- 1L

  for(i in seq_len(dataList$ngroups)) {

    manifolds[[k]] <- list(manifold = "euclidean",
                           parameters = means_group[i])
    k <- k+1L

    manifolds[[k]] <- list(manifold = "euclidean",
                           parameters = S_group[i])
    k <- k+1L

  }

  #### Result ####

  return(manifolds)

}

transformations_lmvnorm <- function() {

  #### Result ####

  return(list())

}

estimators_lmvnorm <- function(dataList, data_param, trans) {

  list2env(data_param, envir = environment())

  estimators <- list()
  k <- 1L

  for(i in seq_len(dataList$ngroups)) {

    for(j in seq_along(dataList$patterns[[i]])) {

      pattern <- dataList$patterns[[i]][[j]]
      pick <- pattern$observed_names

      model_covariance <-
        trans[[S_group[i]]][pick, pick, drop = FALSE]
      sample_covariance <- trans[[pattern_S_group[[i]][j]]]
      model_means <-
        trans[[means_group[i]]][pick, , drop = FALSE]
      sample_means <- trans[[pattern_means_group[[i]][j]]]

      estimators[[k]] <- list(
        estimator = "cfa_ml",
        parameters = list(model_covariance,
                          sample_covariance,
                          model_means,
                          sample_means),
        extra = list(
          p = length(pick),
          n = pattern$nobs,
          w = pattern$nobs/dataList$nobs,
          double_names = c("loss", "loglik"),
          matrix_names = c("covariance_residuals", "mean_residuals")
        )
      )
      k <- k+1L

    }

  }

  #### Result ####

  return(estimators)

}
