# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 21/08/2026

# Tell Positron which names list2env() creates below.
if(FALSE) parameters <- transparameters <- init_param <- trans2param <- NULL

#### Function to create the model ####

create_lmean_model <- function(dataList, model, control) {

  data_param <- create_lmean_data_param(dataList = dataList,
                                        control = control)

  #### Model for the transformed parameters ####

  trans <- model_lmean(dataList = dataList,
                       data_param = data_param,
                       control = control)

  #### Model for the parameters ####

  param <- constraints_lmean(trans = trans,
                             dataList = dataList,
                             data_param = data_param,
                             control = control)

  #### Create the initial values for the parameters ####

  init_param <- start_lmean(param = param,
                            trans = trans,
                            dataList = dataList,
                            data_param = data_param,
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

#### Function to create the data parameter names ####

create_lmean_data_param <- function(dataList, control) {

  means_vector <- paste("means", control$subfix, sep = "")

  #### Result ####

  result <- list(means_vector = means_vector)

  return(result)

}

#### Function to create the transformed-parameter model ####

model_lmean <- function(dataList, data_param, control) {

  means_vector <- data_param$means_vector

  list_struct <- list(
    list(name = means_vector,
         type = "matrix",
         dim = c(dataList$nitems, 1L),
         rownames = dataList$item_names,
         colnames = "intrcpt")
  )

  trans <- create_parameters(list_struct)

  #### Result ####

  return(trans)

}

#### Function to create the parameter constraints ####

constraints_lmean <- function(trans, dataList, data_param, control) {

  param <- trans

  #### Result ####

  return(param)

}

#### Function to create starting values ####

start_lmean <- function(param, trans, dataList, data_param, control) {

  means_vector <- data_param$means_vector

  if(control$std.ov) {
    means <- rep(0, dataList$nitems)
  } else {
    means <- colMeans(dataList$data, na.rm = TRUE)
  }

  init_param <- vector("list", length = control$rstarts)

  for(rs in seq_len(control$rstarts)) {

    init_param[[rs]] <- list()

    init_param[[rs]][[means_vector]] <-
      matrix(means,
             nrow = dataList$nitems,
             ncol = 1L,
             dimnames = dimnames(trans[[means_vector]]))

  }

  #### Result ####

  return(init_param)

}

#### Function to create the modelInfo ####

create_lmean_modelInfo <- function(dataList, full_model, control) {

  list2env(full_model, envir = environment())
  list2env(data_param, envir = environment())

  #### Manifolds ####

  manifolds <- manifolds_lmean(param = param,
                               dataList = dataList,
                               data_param = data_param,
                               control = control)

  control_manifold <- create_manifolds(manifolds = manifolds,
                                       structures = param)

  #### Transformations ####

  transforms <- transformations_lmean(trans = trans,
                                      dataList = dataList,
                                      data_param = data_param,
                                      control = control)

  control_transform <- create_transforms(transforms = transforms,
                                         structures = trans)

  #### Estimators ####

  estimators <- estimators_lmean(trans = trans,
                                 dataList = dataList,
                                 data_param = data_param,
                                 control = control)

  control_estimator <- create_estimators(estimators = estimators,
                                         structures = trans)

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

  #### Result ####

  modelInfo <- list(param = param,
                    moment_estimator = "lmean",
                    trans = trans,
                    nparam = nparam,
                    ntrans = ntrans,
                    parameters_labels = parameters_labels,
                    transparameters_labels = transparameters_labels,
                    propagate_uncertainty = isTRUE(control$propagate_uncertainty),
                    dof = dataList$npatterns - nparam,
                    control_manifold = control_manifold,
                    control_transform = control_transform,
                    control_estimator = control_estimator,
                    control_optimizer = control_optimizer)

  return(modelInfo)

}

#### Function to create the manifolds ####

manifolds_lmean <- function(param, dataList, data_param, control) {

  manifolds <- list(
    list(manifold = "euclidean",
         parameters = data_param$means_vector)
  )

  #### Result ####

  return(manifolds)

}

#### Function to create the transformations ####

transformations_lmean <- function(trans, dataList, data_param, control) {

  transforms <- list()

  #### Result ####

  return(transforms)

}

#### Function to create the estimators ####

estimators_lmean <- function(trans, dataList, data_param, control) {

  estimators <- list()

  #### Result ####

  return(estimators)

}
