# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 06/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) parameters <- transparameters <- init_param <- trans2param <- NULL

#### Function to create the model ####

create_lpoly_model <- function(dataList, model = NULL, control) {

  # Generate the model syntax and initial parameter values.

  #### Parameter-block names ####

  data_param <- create_lpoly_data_param(dataList = dataList,
                                        control = control)

  #### Model for the transformed parameters ####

  trans <- model_lpoly(dataList = dataList,
                       data_param = data_param,
                       control = control)

  #### Model for the parameters ####

  param <- constraints_lpoly(dataList = dataList,
                             data_param = data_param,
                             trans = trans,
                             control = control)

  #### Fixed parameters and equality constraints ####

  model_constraints <- apply_model_lpoly(model = model,
                                         param = param,
                                         trans = trans,
                                         data_param = data_param,
                                         control = control)

  param <- model_constraints$param
  trans <- model_constraints$trans

  #### Create the initial values for the parameters ####

  init_param <- start_lpoly(dataList = dataList,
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

create_lpoly_modelInfo <- function(dataList, full_model, control) {

  # Generate the manifold, transformation, estimator, and optimizer structures.

  list2env(full_model, envir = environment())

  #### Manifolds ####

  manifolds <- manifolds_lpoly(dataList = dataList,
                               data_param = data_param,
                               param = param,
                               control = control)

  control_manifold <- create_manifolds(manifolds = manifolds,
                                       structures = param)

  #### Transformations ####

  transforms <- transformations_lpoly(dataList = dataList,
                                       data_param = data_param,
                                       trans = trans,
                                       control = control)

  control_transform <- create_transforms(transforms = transforms,
                                         structures = trans)

  #### Estimators ####

  estimators <- estimators_lpoly(dataList = dataList,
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
                    moment_estimator = "lpoly",
                    trans = trans,
                    nparam = nparam,
                    ntrans = ntrans,
                    parameters_labels = parameters_labels,
                    transparameters_labels = transparameters_labels,
                    dof = dataList$npatterns-nparam,
                    control_manifold = control_manifold,
                    control_transform = control_transform,
                    control_estimator = control_estimator,
                    control_optimizer = control_optimizer)

  return(modelInfo)

}

#### Auxiliary functions for create_lpoly_model ####

create_lpoly_data_param <- function(dataList, control) {

  taus_item <- paste0("taus", dataList$item_label, control$subfix)
  X_matrix <- paste0("X", control$subfix)
  S_matrix <- paste0("S", control$subfix)

  #### Result ####

  result <- list(taus_item = taus_item,
                 X_matrix = X_matrix,
                 S_matrix = S_matrix)

  return(result)

}

model_lpoly <- function(dataList, data_param, control) {

  list2env(data_param, envir = environment())

  list_struct <- list()
  k <- 1L

  #### Thresholds ####

  for(i in seq_len(dataList$nitems)) {

    list_struct[[k]] <- list(name = taus_item[i],
                             type = "matrix",
                             dim = c(dataList$K[i], 1L),
                             rownames = seq_len(dataList$K[i]),
                             colnames = dataList$item_label[i])
    k <- k+1L

  }

  #### Positive-semidefinite parameterization ####

  if(control$positive) {

    list_struct[[k]] <- list(name = X_matrix,
                             type = "matrix",
                             dim = c(dataList$nitems, dataList$nitems),
                             rownames = dataList$item_label,
                             colnames = dataList$item_label)
    k <- k+1L

  }

  #### Correlation matrix ####

  list_struct[[k]] <- list(name = S_matrix,
                           type = "matrix",
                           dim = c(dataList$nitems, dataList$nitems),
                           rownames = dataList$item_label,
                           colnames = dataList$item_label,
                           symmetric = TRUE)

  #### Result ####

  result <- create_parameters(list_struct)

  return(result)

}

start_lpoly <- function(dataList, data_param, param, trans, control) {

  list2env(data_param, envir = environment())

  threslds <- lapply(dataList$taus, FUN = function(x) {
    x[!is.infinite(x)]
  })

  init_param <- vector("list", length = control$rstarts)

  for(rs in seq_len(control$rstarts)) {

    init_param[[rs]] <- list()

    #### Thresholds ####

    for(i in seq_len(dataList$nitems)) {

      init_param[[rs]][[taus_item[i]]] <-
        matrix(threslds[[i]], ncol = 1L,
               dimnames = dimnames(trans[[taus_item[i]]]))

    }

    #### Correlation matrix ####

    if(control$positive) {

      init_param[[rs]][[X_matrix]] <- real_sqrtmat(dataList$S)
      dimnames(init_param[[rs]][[X_matrix]]) <- dimnames(trans[[X_matrix]])

      init_param[[rs]][[S_matrix]] <-
        crossprod(init_param[[rs]][[X_matrix]])
      dimnames(init_param[[rs]][[S_matrix]]) <- dimnames(trans[[S_matrix]])

    } else {

      init_param[[rs]][[S_matrix]] <- dataList$S
      dimnames(init_param[[rs]][[S_matrix]]) <- dimnames(trans[[S_matrix]])

    }

  }

  #### Result ####

  return(init_param)

}

#### Auxiliary functions for create_lpoly_modelInfo ####

manifolds_lpoly <- function(dataList, data_param, param, control) {

  list2env(data_param, envir = environment())

  if(control$positive) {

    manifolds <- list(
      list(manifold = "euclidean",
           parameters = list(param[taus_item])),
      list(manifold = "oblq",
           parameters = X_matrix,
           extra = list(p = dataList$nitems,
                        q = dataList$nitems))
    )

  } else {

    manifolds <- list(
      list(manifold = "euclidean",
           parameters = list(param[taus_item])),
      list(manifold = "euclidean",
           parameters = S_matrix)
    )

  }

  #### Result ####

  return(manifolds)

}

transformations_lpoly <- function(dataList, data_param, trans, control) {

  list2env(data_param, envir = environment())

  transforms <- list()

  if(control$positive) {

    transforms[[1L]] <- list(transform = "crossprod",
                             parameters_in = X_matrix,
                             parameters_out = S_matrix,
                             extra = list(p = dataList$nitems))

  }

  #### Result ####

  return(transforms)

}

estimators_lpoly <- function(dataList, data_param, trans, control) {

  list2env(data_param, envir = environment())

  estimators <- list()
  k <- 1L

  estimators[[k]] <- list(estimator = "polycor",
                          parameters = c(list(trans[[S_matrix]]),
                                         trans[taus_item]),
                          extra = list(n = dataList$n,
                                       p = dataList$nitems,
                                       N = dataList$nobs))
  k <- k+1L

  if(control$reg) {

    lower_indices <- which(lower.tri(trans[[S_matrix]], diag = TRUE))

    estimators[[k]] <- list(estimator = "logdetR",
                            parameters = S_matrix,
                            extra = list(lower_indices = lower_indices-1L,
                                         p = dataList$nitems,
                                         logdetw = control$penalties$logdet$w))

  }

  #### Result ####

  return(estimators)

}
