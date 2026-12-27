# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 17/08/2026

# Tell Positron which names list2env() creates below.
if(FALSE) parameters <- transparameters <- init_param <- trans2param <- NULL

#### Function to create the model ####

create_lyule_model <- function(dataList, model = NULL, control) {

  # Generate the model syntax and initial parameter values.

  #### Parameter-block names ####

  data_param <- create_lyule_data_param(dataList = dataList,
                                        control = control)

  #### Model for the transformed parameters ####

  trans <- model_lyule(dataList = dataList,
                       data_param = data_param,
                       control = control)

  #### Model for the parameters ####

  param <- constraints_lyule(dataList = dataList,
                             data_param = data_param,
                             trans = trans,
                             control = control)

  #### Create the initial values for the parameters ####

  init_param <- start_lyule(dataList = dataList,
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

create_lyule_modelInfo <- function(dataList, full_model, control) {

  # Generate the manifold, transformation, estimator, and optimizer structures.

  list2env(full_model, envir = environment())

  #### Manifolds ####

  manifolds <- manifolds_lyule(dataList = dataList,
                               data_param = data_param,
                               param = param,
                               control = control)

  control_manifold <- create_manifolds(manifolds = manifolds,
                                       structures = param)

  #### Transformations ####

  transforms <- transformations_lyule(dataList = dataList,
                                       data_param = data_param,
                                       trans = trans,
                                       control = control)

  control_transform <- create_transforms(transforms = transforms,
                                         structures = trans)

  #### Estimators ####

  estimators <- estimators_lyule(dataList = dataList,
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
                    moment_estimator = "lyule",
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

#### Auxiliary functions for create_lyule_model ####

create_lyule_data_param <- function(dataList, control) {

  S_matrix <- paste0("S", control$subfix)

  #### Result ####

  result <- list(S_matrix = S_matrix)

  return(result)

}

model_lyule <- function(dataList, data_param, control) {

  list2env(data_param, envir = environment())

  list_struct <- list(
    list(name = S_matrix,
         type = "matrix",
         dim = c(dataList$nitems, dataList$nitems),
         rownames = dataList$item_names,
         colnames = dataList$item_names,
         symmetric = TRUE)
  )

  #### Result ####

  result <- create_parameters(list_struct)

  return(result)

}

constraints_lyule <- function(dataList, data_param, trans, control) {

  list2env(data_param, envir = environment())

  param <- trans

  # Yule association matrices have unit diagonal.
  diag(param[[S_matrix]]) <- "1"

  #### Result ####

  return(param)

}

start_lyule <- function(dataList, data_param, param, trans, control) {

  list2env(data_param, envir = environment())

  init_param <- vector("list", length = control$rstarts)

  for(rs in seq_len(control$rstarts)) {

    init_param[[rs]] <- list()
    init_param[[rs]][[S_matrix]] <- diag(1, nrow = dataList$nitems,
                                         ncol = dataList$nitems)
    dimnames(init_param[[rs]][[S_matrix]]) <- dimnames(trans[[S_matrix]])

  }

  #### Result ####

  return(init_param)

}

#### Auxiliary functions for create_lyule_modelInfo ####

manifolds_lyule <- function(dataList, data_param, param, control) {

  list2env(data_param, envir = environment())

  manifolds <- list(
    list(manifold = "euclidean",
         parameters = S_matrix)
  )

  #### Result ####

  return(manifolds)

}

transformations_lyule <- function(dataList, data_param, trans, control) {

  #### Result ####

  return(list())

}

estimators_lyule <- function(dataList, data_param, trans, control) {

  #### Result ####

  return(list())

}
