# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026

#### Function to create group-specific parameter-block names ####

group_names_lrotate <- function(name, group_label) {

  if(length(group_label) < 2L) {
    result <- rep(name, length(group_label))
  } else {
    result <- paste(name, group_label, sep = ".")
  }

  #### Result ####

  return(result)

}

#### Function to create the dataList ####

create_lrotate_dataList <- function(fit = NULL, lambda = NULL, psi = NULL,
                                    projection, rotation) {

  if(!is.null(fit)) {

    result <- create_lrotate_dataList_fit(
      fit = fit,
      projection = projection,
      rotation = rotation
    )

  } else {

    result <- create_lrotate_dataList_matrices(
      lambda = lambda,
      psi = psi,
      projection = projection,
      rotation = rotation
    )

  }

  #### Result ####

  return(result)

}

#### Function to create the dataList from a fitted CFA model ####

create_lrotate_dataList_fit <- function(fit, projection, rotation) {

  source_data_param <- fit@dataList$data_param
  ngroups <- fit@dataList$ngroups

  ulambda_group <- source_data_param$lambda_group
  upsi_group <- source_data_param$psi_group
  ualpha_group <- source_data_param$alpha_group

  if(length(ulambda_group) != ngroups ||
     length(upsi_group) != ngroups ||
     length(ualpha_group) != ngroups) {
    stop("The fitted lcfa object contains incompatible group-specific parameter blocks")
  }

  lambda <- fit@transformed_pars[ulambda_group]
  psi <- fit@transformed_pars[upsi_group]
  alpha <- fit@transformed_pars[ualpha_group]

  valid_lambda <- vapply(lambda,
                         FUN = \(x) is.matrix(x) && is.numeric(x),
                         FUN.VALUE = logical(1L))
  valid_psi <- vapply(psi,
                      FUN = \(x) is.matrix(x) && is.numeric(x),
                      FUN.VALUE = logical(1L))
  valid_alpha <- vapply(alpha,
                        FUN = \(x) is.matrix(x) && is.numeric(x),
                        FUN.VALUE = logical(1L))

  if(!all(valid_lambda) || !all(valid_psi) || !all(valid_alpha)) {
    stop("The fitted lcfa object contains invalid lambda, psi, or alpha matrices")
  }

  item_label <- lapply(lambda, rownames)
  factor_label <- lapply(lambda, colnames)
  nitems <- lapply(lambda, nrow)
  nfactors <- lapply(lambda, ncol)

  for(i in seq_len(ngroups)) {

    q <- nfactors[[i]]

    if(!identical(dim(psi[[i]]), c(q, q)) ||
       !identical(dim(alpha[[i]]), c(q, 1L))) {
      stop("The fitted lcfa object contains incompatible psi or alpha dimensions")
    }

  }

  identity_psi <- vapply(seq_len(ngroups), FUN = \(i) {
    identity_psi_lrotate(fit = fit,
                         psi_name = upsi_group[i],
                         psi = psi[[i]])
  }, FUN.VALUE = logical(1L))

  orthogonal <- projection == "orth"

  dataList <- list(
    data = lambda,
    source = "lcfa",
    ngroups = ngroups,
    group = fit@dataList$group,
    group_label = fit@dataList$group_label,
    item_label = item_label,
    factor_label = factor_label,
    nitems = nitems,
    nfactors = nfactors,
    nobs = fit@dataList$nobs,
    projection = projection,
    rotation = rotation,
    estimator = rotation,
    positive = isTRUE(fit@dataList$positive),
    orthogonal = orthogonal,
    identity_psi = identity_psi,
    meanstructure = fit@dataList$meanstructure,
    se_type = fit@dataList$se_type,
    source_dof = fit@modelInfo$dof,
    source_nparam = fit@modelInfo$nparam,
    source_data_param = source_data_param,
    source_param = fit@modelInfo$param,
    source_trans = fit@modelInfo$trans,
    source_parameters = fit@parameters,
    source_transformed_pars = fit@transformed_pars,
    source_control_manifold = fit@modelInfo$control_manifold,
    source_control_transform = fit@modelInfo$control_transform
  )

  #### Result ####

  return(dataList)

}

#### Function to create the dataList from matrices ####

create_lrotate_dataList_matrices <- function(lambda, psi,
                                             projection, rotation) {

  ngroups <- length(lambda)
  group_label <- names(lambda)
  item_label <- lapply(lambda, rownames)
  factor_label <- lapply(lambda, colnames)
  nitems <- lapply(lambda, nrow)
  nfactors <- lapply(lambda, ncol)

  alpha <- lapply(seq_len(ngroups), FUN = \(i) {
    matrix(0,
           nrow = nfactors[[i]],
           ncol = 1L,
           dimnames = list(factor_label[[i]], "intrcp"))
  })
  names(alpha) <- group_label

  source_data_param <- list(
    lambda_group = group_names_lrotate("lambda", group_label),
    psi_group = group_names_lrotate("psi", group_label),
    alpha_group = group_names_lrotate("alpha", group_label)
  )

  source_model <- create_lrotate_source_model(
    lambda = lambda,
    psi = psi,
    alpha = alpha,
    source_data_param = source_data_param
  )

  identity_psi <- vapply(psi,
                         FUN = identity_matrix_lrotate,
                         FUN.VALUE = logical(1L))

  orthogonal <- projection == "orth"

  dataList <- list(
    data = lambda,
    source = "matrices",
    ngroups = ngroups,
    group = NULL,
    group_label = group_label,
    item_label = item_label,
    factor_label = factor_label,
    nitems = nitems,
    nfactors = nfactors,
    nobs = vector("list", ngroups),
    projection = projection,
    rotation = rotation,
    estimator = rotation,
    positive = FALSE,
    orthogonal = orthogonal,
    identity_psi = identity_psi,
    meanstructure = FALSE,
    se_type = NULL,
    source_dof = NA_integer_,
    source_nparam = 0L,
    source_data_param = source_data_param,
    source_param = source_model$param,
    source_trans = source_model$trans,
    source_parameters = source_model$param,
    source_transformed_pars = source_model$param,
    source_control_manifold = list(),
    source_control_transform = list()
  )

  #### Result ####

  return(dataList)

}
