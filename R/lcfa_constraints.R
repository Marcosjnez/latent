# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) {
  chol_blocks <- structural_group <- observed_group <- NULL
  delta_scales <- delta_group <- NULL
  cov_params <- S_group <- means_params <- M_group <- NULL
}

constraints_lcfa <- function(dataList, data_param, trans, control) {

  list2env(data_param, envir = environment())

  fixed <- vector("list")
  nonfixed <- vector("list")
  fixed_values_list <- vector("list")

  #### Replace latent labels by lavaan labels ####

  for(i in seq_len(dataList$ngroups)) {

    group_names <- c(lambda_group[i], theta_group[i], psi_group[i],
                     nu_group[i], alpha_group[i])
    model_blocks <- list(dataList$model[[i]]$lambda,
                         dataList$model[[i]]$theta,
                         dataList$model[[i]]$psi,
                         dataList$model[[i]]$nu,
                         dataList$model[[i]]$alpha)
    if(dataList$positive) {
      model_blocks[[2L]] <- chol_blocks[[xtheta_group[i]]]$output_labels
      model_blocks[[3L]] <- chol_blocks[[xpsi_group[i]]]$output_labels
    }

    if(structural_group[i]) {
      # getmodel_fromlavaan() already places lavaan's user label, or its
      # automatically generated plabel, in every free beta entry.
      group_names <- c(group_names, B_group[i])
      model_blocks <- c(model_blocks, list(dataList$model[[i]]$beta))
    }

    if(isTRUE(dataList$conditional_x)) {
      group_names <- c(group_names, Gamma_group[i])
      model_blocks <- c(model_blocks, list(dataList$model[[i]]$gamma))
    }

    if(.lcfa_has_thresholds(dataList)) {
      group_names <- c(group_names, kappa_group[i])
      model_blocks <- c(model_blocks, list(dataList$model[[i]]$tau))
    }
    if(delta_scales[i]) {
      group_names <- c(group_names, delta_group[i])
      model_blocks <- c(model_blocks, list(dataList$model[[i]]$delta))
    }

    names(model_blocks) <- group_names

    nonfixed[group_names] <- lapply(model_blocks, FUN = \(x) {
      which(is.na(suppressWarnings(as.numeric(x))))
    })
    fixed[group_names] <- lapply(model_blocks, FUN = \(x) {
      which(!is.na(suppressWarnings(as.numeric(x))))
    })
    fixed_values_list[group_names] <- lapply(model_blocks, FUN = \(x) {
      numerals <- suppressWarnings(as.numeric(x))
      numerals[!is.na(numerals)]
    })

    for(nm in group_names) {
      trans[[nm]][nonfixed[[nm]]] <-
        model_blocks[[nm]][nonfixed[[nm]]]
    }

    if(!dataList$positive && !control$deltaparam) {

      p <- dataList$nitems[[i]]
      diag_indices <- seq.int(1L, p*p, by = p+1L)
      free_diag <- diag_indices %in% nonfixed[[theta_group[i]]]
      theta_diag_labels <- diag(trans[[theta_group[i]]])

      trans[[sqrtvars_group[i]]][free_diag] <-
        paste0("sqrt(", theta_diag_labels[free_diag], ")")

    }

  }

  #### Model for the parameters ####

  param <- list()

  for(i in seq_len(dataList$ngroups)) {

    p <- dataList$nitems[[i]]
    q <- dataList$nfactors[[i]]
    fiml_missing <- isTRUE(dataList$direct_fiml) ||
      isTRUE(dataList$fiml_moments)

    param[[lambda_group[i]]] <- trans[[lambda_group[i]]]
    param[[lambda_group[i]]][fixed[[lambda_group[i]]]] <-
      fixed_values_list[[lambda_group[i]]]

    for(nm in intersect(c(B_group[i], Gamma_group[i]), names(trans))) {
      param[[nm]] <- trans[[nm]]
      param[[nm]][fixed[[nm]]] <- fixed_values_list[[nm]]
    }

    if(dataList$positive) {

      for(nm in c(xtheta_group[i], xpsi_group[i])) {
        covariance <- chol_blocks[[nm]]$covariance
        if(nm %in% names(trans)) {
          param[[nm]] <- trans[[nm]]
        } else {
          param[[covariance]] <- trans[[covariance]]
          param[[covariance]][] <- fixed_values_list[[covariance]]
        }
      }

    } else {

      param[[theta_group[i]]] <- trans[[theta_group[i]]]
      param[[theta_group[i]]][fixed[[theta_group[i]]]] <-
        fixed_values_list[[theta_group[i]]]

      if(control$deltaparam) {

        diag(param[[theta_group[i]]]) <- "1"

      } else {

        diag_indices <- seq.int(1L, p*p, by = p+1L)
        free_diag <- diag_indices %in% nonfixed[[theta_group[i]]]
        theta_diag <- diag(param[[theta_group[i]]])
        theta_diag[free_diag] <- "1"
        diag(param[[theta_group[i]]]) <- theta_diag

        param[[sqrtvars_group[i]]] <- setNames(
          rep(0, p),
          names(trans[[sqrtvars_group[i]]])
        )
        param[[sqrtvars_group[i]]][free_diag] <-
          trans[[sqrtvars_group[i]]][free_diag]

      }

      param[[psi_group[i]]] <- trans[[psi_group[i]]]
      param[[psi_group[i]]][fixed[[psi_group[i]]]] <-
        fixed_values_list[[psi_group[i]]]

    }

    #### Sample covariance and thresholds ####

    if(!is.null(dataList$dwls_x)) {
      observed <- dataList$dwls_x[[i]]$observed
      nm <- observed_group[i]
      param[[nm]] <- observed
      free <- (control$free_S & grepl("~~", names(observed), fixed = TRUE)) |
        (control$free_M & endsWith(names(observed), "~1")) |
        (control$free_taus & grepl("|", names(observed), fixed = TRUE))
      if(any(free)) param[[nm]][free] <- trans[[nm]][free]
    }

    if(control$free_S) {

      param[S_group[[i]]] <- cov_params[[i]][S_group[[i]]]

      for(j in seq_along(S_group[[i]])) {

        S_name <- S_group[[i]][j]
        statistic_labels <- if(isTRUE(dataList$conditional_x)) {
          S <- trans[[S_name]]
          S[lower.tri(S, diag = TRUE)]
        } else {
          rownames(NVCOV_cov[[i]][[j]])
        }

        if(is.null(statistic_labels)) {
          stop("The sample covariance matrix must have parameter labels before it can be freed.")
        }

        free_statistics <- trans[[S_name]] %in% statistic_labels
        param[[S_name]][free_statistics] <-
          trans[[S_name]][free_statistics]

      }

    } else {
      param[S_group[[i]]] <- cov_params[[i]][S_group[[i]]]
    }

    if(control$free_taus) {
      param[taus_group[[i]]] <- trans[taus_group[[i]]]
    } else {
      param[taus_group[[i]]] <- cov_params[[i]][taus_group[[i]]]
    }

    if(.lcfa_has_thresholds(dataList)) {
      param[S_group[[i]]] <- lapply(param[S_group[[i]]], FUN = \(x) {
        diag(x) <- 1
        return(x)
      })
    }

    #### Sample means ####

    if(control$free_M && !isTRUE(dataList$correlation_only) &&
       control$meanstructure &&
       dataList$cor == "pearson") {
      param[M_group[[i]]] <- trans[M_group[[i]]]
    } else {
      param[M_group[[i]]] <- means_params[[i]][M_group[[i]]]
    }

    #### Observed and latent intercepts ####

    if(!control$meanstructure && !fiml_missing) {

      if(!is.null(dataList$dwls_x) && dataList$cor == "pearson") {
        param[[nu_group[i]]] <- matrix(dataList$sample.mean[[i]], ncol = 1L,
                                        dimnames = dimnames(trans[[nu_group[i]]]))
      } else if(dataList$cor == "pearson") {
        sample_mean_name <- M_group[[i]][1L]
        param[[nu_group[i]]] <- means_params[[i]][[sample_mean_name]]
      } else {
        param[[nu_group[i]]] <- matrix(
          0, nrow = p, ncol = 1L,
          dimnames = dimnames(trans[[nu_group[i]]])
        )
      }

      param[[alpha_group[i]]] <- matrix(
        0, nrow = q, ncol = 1L,
        dimnames = dimnames(trans[[alpha_group[i]]])
      )

    } else {

      param[[nu_group[i]]] <- trans[[nu_group[i]]]
      param[[nu_group[i]]][fixed[[nu_group[i]]]] <-
        fixed_values_list[[nu_group[i]]]

      param[[alpha_group[i]]] <- trans[[alpha_group[i]]]
      param[[alpha_group[i]]][fixed[[alpha_group[i]]]] <-
        fixed_values_list[[alpha_group[i]]]

    }

    #### Unstandardized ordinal thresholds ####

    if(.lcfa_has_thresholds(dataList)) {
      param[[kappa_group[i]]] <- trans[[kappa_group[i]]]
      param[[kappa_group[i]]][fixed[[kappa_group[i]]]] <-
        fixed_values_list[[kappa_group[i]]]
    }

    #### Delta parameterization ####

    if(control$deltaparam) {

      if(delta_scales[i]) {
        nm <- delta_group[i]
        param[[nm]] <- trans[[nm]]
        param[[nm]][fixed[[nm]]] <- fixed_values_list[[nm]]
      } else if(!is.null(dataList$dwls_x) && .lcfa_has_thresholds(dataList)) {
        # Delta fixes the conditional response variances at one.
        param[[delta_group[i]]] <- matrix(1, nrow = p, ncol = 1L,
                                          dimnames = dimnames(trans[[delta_group[i]]]))
      } else if(control$std.ov && !fiml_missing && !isTRUE(dataList$conditional_x)) {
        # param[[delta_group[i]]] <- matrix(
        #   1, nrow = p, ncol = 1L,
        #   dimnames = dimnames(trans[[delta_group[i]]])
        # )
        param[[delta_group[i]]] <- matrix(diag(param[[S_group[[i]]]]),
                                          nrow = p, ncol = 1L,
                                          dimnames = dimnames(trans[[delta_group[i]]]))
      } else {
        param[[delta_group[i]]] <- trans[[delta_group[i]]]
      }

    }

  }

  #### Result ####

  result <- list(param = param,
                 trans = trans,
                 fixed = fixed,
                 nonfixed = nonfixed,
                 fixed_values_list = fixed_values_list)

  return(result)

}
