# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026

# Tell Positron which names list2env() creates below.
if(FALSE) parameters <- transparameters <- init_param <- trans2param <- NULL

#### Function to create fixed source matrix structures ####

create_lrotate_source_model <- function(lambda, psi, alpha,
                                        source_data_param) {

  list2env(source_data_param, envir = environment())

  list_struct <- list()
  k <- 1L

  for(i in seq_along(lambda)) {

    p <- nrow(lambda[[i]])
    q <- ncol(lambda[[i]])
    item_label <- rownames(lambda[[i]])
    factor_label <- colnames(lambda[[i]])

    list_struct[[k]] <- list(
      name = lambda_group[i],
      type = "matrix",
      dim = c(p, q),
      rownames = item_label,
      colnames = factor_label
    )
    k <- k+1L

    list_struct[[k]] <- list(
      name = psi_group[i],
      type = "matrix",
      dim = c(q, q),
      rownames = factor_label,
      colnames = factor_label,
      symmetric = TRUE
    )
    k <- k+1L

    list_struct[[k]] <- list(
      name = alpha_group[i],
      type = "matrix",
      dim = c(q, 1L),
      rownames = factor_label,
      colnames = "intrcp"
    )
    k <- k+1L

  }

  trans <- create_parameters(list_struct)
  param <- list()

  for(i in seq_along(lambda)) {

    param[[lambda_group[i]]] <- lambda[[i]]
    dimnames(param[[lambda_group[i]]]) <-
      dimnames(trans[[lambda_group[i]]])

    param[[psi_group[i]]] <- psi[[i]]
    dimnames(param[[psi_group[i]]]) <-
      dimnames(trans[[psi_group[i]]])

    param[[alpha_group[i]]] <- alpha[[i]]
    dimnames(param[[alpha_group[i]]]) <-
      dimnames(trans[[alpha_group[i]]])

  }

  #### Result ####

  result <- list(param = param,
                 trans = trans)

  return(result)

}

#### Function to create the model ####

create_lrotate_model <- function(dataList, control, start = control[["start"]]) {

  data_param <- create_lrotate_data_param(dataList = dataList)

  #### Model for the transformed parameters ####

  trans <- model_lrotate(dataList = dataList,
                         data_param = data_param)

  #### Model for the parameters ####

  param <- constraints_lrotate(trans = trans,
                               dataList = dataList,
                               data_param = data_param,
                               control = control)

  #### Create the initial values for the parameters ####

  init_param <- start_lrotate(trans = trans,
                              dataList = dataList,
                              data_param = data_param,
                              control = control)

  #### Custom initial values ####

  init_param <- custom_init_param(start, init_param)

  # Recompute every transformed quantity from X after custom starts have been
  # inserted. The unrotated CFA parameters remain fixed at the supplied values.
  init_param <- refresh_start_lrotate(init_param = init_param,
                                      trans = trans,
                                      dataList = dataList,
                                      data_param = data_param)

  #### Result ####

  result <- list(param = param,
                 trans = trans,
                 init_param = init_param,
                 data_param = data_param)

  return(result)

}

#### Function to create the parameter-block names ####

create_lrotate_data_param <- function(dataList) {

  source_data_param <- dataList$source_data_param
  group_label <- dataList$group_label

  result <- list(
    ulambda_group = source_data_param$lambda_group,
    upsi_group = source_data_param$psi_group,
    ualpha_group = source_data_param$alpha_group,
    X_group = group_names_lrotate("X", group_label),
    Xinv_group = group_names_lrotate("Xinv", group_label),
    lambda_group = group_names_lrotate("lambda_rotated", group_label),
    psi_group = group_names_lrotate("psi_rotated", group_label),
    latent_cov_group = group_names_lrotate("latent_cov_rotated", group_label),
    alpha_group = group_names_lrotate("alpha_rotated", group_label),
    latent_means_group = group_names_lrotate("latent_means_rotated", group_label)
  )

  #### Result ####

  return(result)

}

#### Function to create the transformed-parameter model ####

model_lrotate <- function(dataList, data_param) {

  list2env(data_param, envir = environment())

  list_struct <- list()
  k <- 1L

  for(i in seq_len(dataList$ngroups)) {

    p <- dataList$nitems[[i]]
    q <- dataList$nfactors[[i]]
    item_names <- dataList$item_label[[i]]
    factor_names <- dataList$factor_label[[i]]

    #### Rotation matrix ####

    list_struct[[k]] <- list(
      name = X_group[i],
      type = "matrix",
      dim = c(q, q),
      rownames = factor_names,
      colnames = factor_names
    )
    k <- k+1L

    #### Inverse rotation matrix ####

    if(!dataList$orthogonal) {

      list_struct[[k]] <- list(
        name = Xinv_group[i],
        type = "matrix",
        dim = c(q, q),
        rownames = factor_names,
        colnames = factor_names
      )
      k <- k+1L

    }

    #### Rotated loadings ####

    list_struct[[k]] <- list(
      name = lambda_group[i],
      type = "matrix",
      dim = c(p, q),
      rownames = item_names,
      colnames = factor_names
    )
    k <- k+1L

    #### Rotated disturbance/factor covariance matrix ####

    list_struct[[k]] <- list(
      name = psi_group[i],
      type = "matrix",
      dim = c(q, q),
      rownames = factor_names,
      colnames = factor_names,
      symmetric = TRUE
    )
    k <- k+1L

    #### Rotated total latent covariance matrix ####

    list_struct[[k]] <- list(
      name = latent_cov_group[i],
      type = "matrix",
      dim = c(q, q),
      rownames = factor_names,
      colnames = factor_names,
      symmetric = TRUE
    )
    k <- k+1L

    #### Rotated structural intercepts/factor means ####

    list_struct[[k]] <- list(
      name = alpha_group[i],
      type = "matrix",
      dim = c(q, 1L),
      rownames = factor_names,
      colnames = "intrcp"
    )
    k <- k+1L

    #### Rotated total latent means ####

    list_struct[[k]] <- list(
      name = latent_means_group[i],
      type = "matrix",
      dim = c(q, 1L),
      rownames = factor_names,
      colnames = "mean"
    )
    k <- k+1L

  }

  rotation_trans <- create_parameters(list_struct)

  duplicated_names <- intersect(names(dataList$source_trans),
                                names(rotation_trans))

  if(length(duplicated_names) > 0L) {
    stop("The rotation parameter-block names conflict with the fitted lcfa model: ",
         paste(duplicated_names, collapse = ", "))
  }

  source_labels <- unique(c(unlist(dataList$source_trans,
                                   use.names = FALSE)))
  rotation_labels <- unique(c(unlist(rotation_trans,
                                     use.names = FALSE)))
  duplicated_labels <- intersect(source_labels, rotation_labels)

  if(length(duplicated_labels) > 0L) {
    stop("The rotation parameter labels conflict with the fitted lcfa model: ",
         paste(duplicated_labels, collapse = ", "))
  }

  trans <- c(dataList$source_trans, rotation_trans)

  #### Result ####

  return(trans)

}

#### Function to create the parameter constraints ####

constraints_lrotate <- function(trans, dataList, data_param, control) {

  list2env(data_param, envir = environment())

  source_names <- names(dataList$source_param)

  if(isTRUE(control$free_previous)) {

    param <- dataList$source_param

  } else {

    missing_source <- setdiff(source_names,
                              names(dataList$source_parameters))

    if(length(missing_source) > 0L) {
      stop("The fitted lcfa object is missing parameter estimate(s): ",
           paste(missing_source, collapse = ", "))
    }

    param <- dataList$source_parameters[source_names]

  }

  for(i in seq_len(dataList$ngroups)) {

    # X is the only new free parameter block for the rotation.
    param[[X_group[i]]] <- trans[[X_group[i]]]

  }

  #### Result ####

  return(param)

}

#### Function to create the modelInfo ####

create_lrotate_modelInfo <- function(dataList, full_model,
                                     control, dots) {

  list2env(full_model, envir = environment())

  #### Manifolds ####

  manifolds <- manifolds_lrotate(dataList = dataList,
                                 data_param = data_param,
                                 dots = dots)

  control_manifold_rotation <-
    create_manifolds(manifolds = manifolds,
                     structures = param)

  if(isTRUE(control$free_previous)) {
    control_manifold <- c(dataList$source_control_manifold,
                          control_manifold_rotation)
  } else {
    control_manifold <- control_manifold_rotation
  }

  #### Transformations ####

  transforms <- transformations_lrotate(dataList = dataList,
                                        data_param = data_param,
                                        trans = trans)

  control_transform_rotation <-
    create_transforms(transforms = transforms,
                      structures = trans)

  control_transform <- c(dataList$source_control_transform,
                         control_transform_rotation)

  #### Estimators ####

  estimators <- estimators_lrotate(dataList = dataList,
                                   data_param = data_param,
                                   dots = dots, trans = trans)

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

  modelInfo <- list(
    param = param,
    trans = trans,
    nparam = nparam,
    ntrans = ntrans,
    parameters_labels = parameters_labels,
    transparameters_labels = transparameters_labels,
    dof = dataList$source_dof,
    rotation = dataList$rotation,
    rotation_spec = dataList$rotation_spec,
    rotation_components = lapply(estimators, FUN = \(x) x$component),
    projection = dataList$projection,
    data_param = data_param,
    source_nparam = dataList$source_nparam,
    control_manifold = control_manifold,
    control_transform = control_transform,
    control_estimator = control_estimator,
    control_optimizer = control_optimizer
  )

  return(modelInfo)

}
