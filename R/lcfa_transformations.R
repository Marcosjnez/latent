# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) {
  chol_blocks <- structural_group <- model_group <- NULL
  raw_cov_group <- raw_slopes_group <- slopes_group <- NULL
}

transformations_lcfa <- function(dataList, data_param, trans, control) {

  list2env(data_param, envir = environment())

  transforms <- list()
  k <- 1L

  for(i in seq_len(dataList$ngroups)) {

    if(dataList$positive) {

      for(nm in c(xpsi_group[i], xtheta_group[i])) {
        block <- chol_blocks[[nm]]
        if(!length(block$positions)) next
        transforms[[k]] <- list(transform = "LLt",
                                parameters_in = nm,
                                parameters_out = block$covariance,
                                extra = list(target = block$target,
                                             variances = block$variances))
        k <- k+1L
      }

    }

    #### Latent structural inverse and covariance matrix ####

    if(structural_group[i]) {

      transforms[[k]] <- list(transform = "inverse_of_I_minusX",
                              parameters_in = B_group[i],
                              parameters_out = A_group[i],
                              extra = list(p = dataList$nfactors[[i]]))
      k <- k+1L

      transforms[[k]] <- list(transform = "XYXt",
                              parameters_in = c(A_group[i], psi_group[i]),
                              parameters_out = latent_cov_group[i],
                              extra = list(p = dataList$nfactors[[i]],
                                           q = dataList$nfactors[[i]]))
      k <- k+1L

    } else {

      lower_latent_cov <- lower.tri(trans[[latent_cov_group[i]]], diag = TRUE)
      transforms[[k]] <- list(transform = "identity",
                              parameters_in = list(trans[[psi_group[i]]][lower_latent_cov]),
                              parameters_out = list(trans[[latent_cov_group[i]]][lower_latent_cov]))
      k <- k+1L

    }

    if(control$deltaparam) {

      transforms[[k]] <- list(transform = "deltaparam",
                              parameters_in = c(delta_group[i],
                                                lambda_group[i],
                                                latent_cov_group[i]),
                              parameters_out = list(diag(trans[[theta_group[i]]])),
                              extra = list(p = nrow(trans[[theta_group[i]]]),
                                           q = nrow(trans[[latent_cov_group[i]]]),
                                           inverse_scale = delta_scales[i]))
      k <- k+1L

    } else if(!dataList$positive) {

      p <- dataList$nitems[[i]]
      diag_indices <- seq.int(1L, p*p, by = p+1L)
      theta_numeric <- suppressWarnings(
        as.numeric(dataList$model[[i]]$theta)
      )
      free_diag <- is.na(theta_numeric[diag_indices])

      if(any(free_diag)) {

        transforms[[k]] <- list(
          # transform = "exponential",
          transform = "square_vector",
          parameters_in = list(trans[[sqrtvars_group[i]]][free_diag]),
          parameters_out = list(diag(trans[[theta_group[i]]])[free_diag])
        )
        k <- k+1L

      }

    }

    #### Model-implied covariance matrix ####

    transforms[[k]] <- list(transform = "sem_cov_model",
                            parameters_in = c(lambda_group[i],
                                              latent_cov_group[i],
                                              theta_group[i]),
                            parameters_out = raw_cov_group[i],
                            extra = list(p = dataList$nitems[[i]],
                                         q = dataList$nfactors[[i]]))
    k <- k+1L

    if(raw_cov_group[i] != model_group[i]) {
      extra <- list(p = dataList$nitems[[i]])
      if(dataList$cor == "pearson") {
        extra$variances <- diag(dataList$sample.cov[[i]])
      }
      transforms[[k]] <- list(transform = "cov2cor",
                              parameters_in = raw_cov_group[i],
                              parameters_out = model_group[i],
                              extra = extra)
      k <- k+1L
    }

    #### Latent means ####

    if(structural_group[i]) {

      transforms[[k]] <- list(transform = "matrix_vector",
                              parameters_in = c(A_group[i], alpha_group[i]),
                              parameters_out = latent_means_group[i],
                              extra = list(p = dataList$nfactors[[i]],
                                           q = dataList$nfactors[[i]]))
      k <- k+1L

    } else {

      transforms[[k]] <- list(transform = "identity",
                              parameters_in = alpha_group[i],
                              parameters_out = latent_means_group[i])
      k <- k+1L

    }

    #### Model-implied observed means ####

    transforms[[k]] <- list(transform = "sem_means_model",
                            parameters_in = c(nu_group[i],
                                              lambda_group[i],
                                              latent_means_group[i]),
                            parameters_out = meanshat_group[i],
                            extra = list(p = dataList$nitems[[i]],
                                         q = dataList$nfactors[[i]]))
    k <- k+1L

    if(isTRUE(dataList$conditional_x)) {
      # Use XtY with transposed input labels for the rectangular products
      # A * Gamma and lambda * latent_slopes.
      latent_slopes <- trans[[Gamma_group[i]]]
      if(structural_group[i]) {
        transforms[[k]] <- list(transform = "XtY",
                                parameters_in = list(t(trans[[A_group[i]]]), latent_slopes),
                                parameters_out = latent_slopes_group[i],
                                extra = list(p = nrow(latent_slopes), q = nrow(latent_slopes),
                                             r = ncol(latent_slopes)))
        k <- k+1L
        latent_slopes <- trans[[latent_slopes_group[i]]]
      }
      transforms[[k]] <- list(transform = "XtY",
                              parameters_in = list(t(trans[[lambda_group[i]]]), latent_slopes),
                              parameters_out = raw_slopes_group[i],
                              extra = list(p = nrow(latent_slopes), q = dataList$nitems[[i]],
                                           r = ncol(latent_slopes)))
      k <- k+1L
      if(raw_slopes_group[i] != slopes_group[i]) {
        transforms[[k]] <- list(transform = "standardize_slopes",
                                parameters_in = list(trans[[raw_slopes_group[i]]],
                                                     diag(trans[[raw_cov_group[i]]])),
                                parameters_out = slopes_group[i])
        k <- k+1L
      }
    }

    #### Model-implied standardized ordinal thresholds ####

    if(.lcfa_has_thresholds(dataList)) {

      threshold_items <- lcfa_threshold_items(
        model_tau = dataList$model[[i]]$tau,
        item_names = dataList$item_label[[i]]
      )-1L

      transforms[[k]] <- list(transform = "tau_param",
                              parameters_in = c(kappa_group[i],
                                                meanshat_group[i],
                                                raw_cov_group[i]),
                              parameters_out = tauhat_group[i],
                              extra = list(p = dataList$nitems[[i]],
                                           threshold_items = threshold_items))
      k <- k+1L

    }

  }

  control_transform <- create_transforms(transforms = transforms,
                                         structures = trans)

  #### Result ####

  return(control_transform)

}
