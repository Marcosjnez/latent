# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026

#### Function to create starting values ####

start_lrotate <- function(trans, dataList, data_param, control) {

  if(!is.null(control$fitted_start)) return(list(control$fitted_start))

  list2env(data_param, envir = environment())

  init_param <- vector("list", length = control$rstarts)

  for(rs in seq_len(control$rstarts)) {

    init_param[[rs]] <- dataList$source_transformed_pars

    for(i in seq_len(dataList$ngroups)) {

      q <- dataList$nfactors[[i]]

      #### Rotation matrix ####

      X <- rorth(q, q)
      dimnames(X) <- dimnames(trans[[X_group[i]]])
      init_param[[rs]][[X_group[i]]] <- X

      #### Derived transformed quantities ####

      init_param[[rs]] <- update_rotation_lrotate(
        x = init_param[[rs]],
        group_index = i,
        trans = trans,
        dataList = dataList,
        data_param = data_param
      )

    }

  }

  #### Result ####

  return(init_param)

}

#### Function to refresh starting transformed quantities ####

refresh_start_lrotate <- function(init_param, trans,
                                  dataList, data_param) {

  list2env(data_param, envir = environment())

  for(rs in seq_along(init_param)) {

    init_param[[rs]][names(dataList$source_transformed_pars)] <-
      dataList$source_transformed_pars

    for(i in seq_len(dataList$ngroups)) {

      init_param[[rs]] <- update_rotation_lrotate(
        x = init_param[[rs]],
        group_index = i,
        trans = trans,
        dataList = dataList,
        data_param = data_param
      )

    }

  }

  #### Result ####

  return(init_param)

}

#### Function to update quantities implied by a rotation matrix ####

update_rotation_lrotate <- function(x, group_index, trans,
                                    dataList, data_param) {

  list2env(data_param, envir = environment())

  i <- group_index
  U <- x[[ulambda_group[i]]]
  psi_0 <- x[[upsi_group[i]]]
  alpha_0 <- x[[ualpha_group[i]]]
  X <- x[[X_group[i]]]

  if(is.null(X) ||
     !identical(dim(X), c(dataList$nfactors[[i]],
                          dataList$nfactors[[i]]))) {
    stop("Invalid starting value for '", X_group[i], "'")
  }

  dimnames(X) <- dimnames(trans[[X_group[i]]])
  x[[X_group[i]]] <- X

  if(dataList$orthogonal) {

    rotated_lambda <- U%*%X

  } else {

    Xinv <- solve(X)
    dimnames(Xinv) <- dimnames(trans[[Xinv_group[i]]])
    x[[Xinv_group[i]]] <- Xinv

    rotated_lambda <- U%*%t(Xinv)

  }

  dimnames(rotated_lambda) <- dimnames(trans[[lambda_group[i]]])
  x[[lambda_group[i]]] <- rotated_lambda

  if(dataList$identity_psi[i]) {
    rotated_psi <- crossprod(X)
  } else {
    rotated_psi <- t(X)%*%psi_0%*%X
  }

  rotated_psi <- 0.5*(rotated_psi+t(rotated_psi))
  dimnames(rotated_psi) <- dimnames(trans[[psi_group[i]]])
  x[[psi_group[i]]] <- rotated_psi

  rotated_latent_cov <- rotated_psi
  dimnames(rotated_latent_cov) <- dimnames(trans[[latent_cov_group[i]]])
  x[[latent_cov_group[i]]] <- rotated_latent_cov

  rotated_alpha <- t(X)%*%alpha_0
  dimnames(rotated_alpha) <- dimnames(trans[[alpha_group[i]]])
  x[[alpha_group[i]]] <- rotated_alpha

  rotated_latent_means <- rotated_alpha
  dimnames(rotated_latent_means) <- dimnames(trans[[latent_means_group[i]]])
  x[[latent_means_group[i]]] <- rotated_latent_means

  #### Result ####

  return(x)

}
