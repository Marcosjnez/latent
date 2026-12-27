# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026

#### Function to create the transformations ####

transformations_lrotate <- function(dataList, data_param, trans) {

  list2env(data_param, envir = environment())

  transforms <- list()
  k <- 1L

  for(i in seq_len(dataList$ngroups)) {

    p <- dataList$nitems[[i]]
    q <- dataList$nfactors[[i]]

    if(dataList$orthogonal) {

      #### Rotated loadings ####

      transforms[[k]] <- list(
        transform = "XY",
        parameters_in = c(ulambda_group[i], X_group[i]),
        parameters_out = lambda_group[i],
        extra = list(p = p, q = q)
      )
      k <- k+1L

    } else {

      #### Inverse rotation matrix ####

      transforms[[k]] <- list(
        transform = "matrix_inverse",
        parameters_in = X_group[i],
        parameters_out = Xinv_group[i],
        extra = list(p = q)
      )
      k <- k+1L

      #### Rotated loadings ####

      transforms[[k]] <- list(
        transform = "XYt",
        parameters_in = c(ulambda_group[i], Xinv_group[i]),
        parameters_out = lambda_group[i],
        extra = list(p = p, q = q)
      )
      k <- k+1L

    }

    #### Rotated disturbance/factor covariance matrix ####

    if(dataList$identity_psi[i]) {

      transforms[[k]] <- list(
        transform = "crossprod",
        parameters_in = X_group[i],
        parameters_out = psi_group[i],
        extra = list(p = q)
      )

    } else {

      transforms[[k]] <- list(
        transform = "XtYX",
        parameters_in = c(X_group[i], upsi_group[i]),
        parameters_out = psi_group[i],
        extra = list(p = q, q = q)
      )

    }

    k <- k+1L

    #### Rotated total latent covariance matrix ####

    lower_latent_cov <- lower.tri(trans[[latent_cov_group[i]]], diag = TRUE)
    transforms[[k]] <- list(
      transform = "identity",
      parameters_in = list(trans[[psi_group[i]]][lower_latent_cov]),
      parameters_out = list(trans[[latent_cov_group[i]]][lower_latent_cov])
    )
    k <- k+1L

    #### Rotated structural intercepts/factor means ####

    transforms[[k]] <- list(
      transform = "XtY",
      parameters_in = c(X_group[i], ualpha_group[i]),
      parameters_out = alpha_group[i],
      extra = list(p = q, q = q, r = 1L)
    )
    k <- k+1L

    #### Rotated total latent means ####

    transforms[[k]] <- list(
      transform = "identity",
      parameters_in = alpha_group[i],
      parameters_out = latent_means_group[i]
    )
    k <- k+1L

  }

  #### Result ####

  return(transforms)

}
