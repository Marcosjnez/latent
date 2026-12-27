# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

#### Auxiliary functions for create_lcfa_model ####

create_lcfa_data_param <- function(dataList, control) {

  ngroups <- dataList$ngroups
  sep <- if(ngroups < 2L) "" else "."

  #### Model parameter-block names ####

  lambda_group <- paste("lambda", dataList$group_label, sep = sep)
  alpha_group <- paste("alpha", dataList$group_label, sep = sep)
  latent_means_group <- paste("latent_means", dataList$group_label, sep = sep)
  B_group <- paste("B", dataList$group_label, sep = sep)
  A_group <- paste("A", dataList$group_label, sep = sep)
  Gamma_group <- paste("Gamma", dataList$group_label, sep = sep)
  latent_slopes_group <- paste("latent_slopes", dataList$group_label, sep = sep)
  slopes_group <- paste("slopes", dataList$group_label, sep = sep)
  delta_scales <- rep(FALSE, ngroups)
  if(!is.null(dataList$dwls_x) && control$deltaparam && .lcfa_has_thresholds(dataList)) {
    delta_scales <- vapply(dataList$model, function(m) {
      s <- suppressWarnings(as.numeric(m$delta))
      any(is.na(s) | s != 1)
    }, logical(1L))
  }
  standardized <- isTRUE(dataList$response_cor) | delta_scales
  raw_slopes_group <- ifelse(!is.null(dataList$dwls_x) & standardized,
                             paste("response_slopes", dataList$group_label, sep = sep),
                             slopes_group)
  observed_group <- paste("observed", dataList$group_label, sep = sep)
  psi_group <- paste("psi", dataList$group_label, sep = sep)
  latent_cov_group <- paste("latent_cov", dataList$group_label, sep = sep)

  structural_group <- vapply(dataList$model, FUN = \(x) {
    beta <- suppressWarnings(as.numeric(x$beta))
    any(is.na(beta) | beta != 0)
  }, FUN.VALUE = logical(1L))
  theta_group <- paste("theta", dataList$group_label, sep = sep)
  sqrtvars_group <- paste("sqrtvars", dataList$group_label, sep = sep)
  xpsi_group <- paste("xpsi", dataList$group_label, sep = sep)
  xtheta_group <- paste("xtheta", dataList$group_label, sep = sep)
  chol_blocks <- list()
  if(dataList$positive) {
    for(i in seq_len(ngroups)) {
      chol_blocks[[xtheta_group[i]]] <-
        .lcfa_cholesky_block(dataList$model[[i]]$theta, theta_group[i],
                            dataList$item_label[[i]])
      chol_blocks[[xpsi_group[i]]] <-
        .lcfa_cholesky_block(dataList$model[[i]]$psi, psi_group[i],
                            dataList$factor_label[[i]])
    }
    chol_blocks <- .lcfa_cholesky_equalities(chol_blocks, dataList$model)
  }
  model_group <- paste("model", dataList$group_label, sep = sep)
  raw_cov_group <- ifelse(standardized, paste("response_cov", dataList$group_label, sep = sep),
                          model_group)
  nu_group <- paste("nu", dataList$group_label, sep = sep)
  meanshat_group <- paste("meanshat", dataList$group_label, sep = sep)
  delta_group <- paste("delta", dataList$group_label, sep = sep)
  kappa_group <- paste("kappa", dataList$group_label, sep = sep)
  tauhat_group <- paste("tauhat", dataList$group_label, sep = sep)

  #### Sample-statistic parameters ####

  S_group <- vector("list", length = ngroups)
  taus_group <- vector("list", length = ngroups)
  M_group <- vector("list", length = ngroups)
  means_params <- vector("list", length = ngroups)
  means_params_labels <- vector("list", length = ngroups)
  cov_params <- vector("list", length = ngroups)
  cov_params_labels <- vector("list", length = ngroups)
  VCOV_means <- vector("list", length = ngroups)
  VCOV_cov <- vector("list", length = ngroups)
  NVCOV_means <- vector("list", length = ngroups)
  NVCOV_cov <- vector("list", length = ngroups)
  nobs_ij <- vector("list", length = ngroups)

  if(!is.null(dataList$dwls_x)) {

    # Conditional DWLS uses a single vector of sample statistics per group.
    for(i in seq_len(ngroups)) nobs_ij[[i]] <- dataList$nobs[[i]]

  } else if(isTRUE(dataList$sample_stats_only) && !isTRUE(dataList$conditional_x)) {

    for(i in seq_len(ngroups)) {

      subfix <- if(ngroups < 2L) "" else paste0(".", dataList$group_label[i])
      items <- dataList$item_label[[i]]
      p <- length(items)

      means_name <- paste0("means", subfix)
      means_struct <- create_parameters(list(
        list(name = means_name,
             type = "matrix",
             dim = c(p, 1L),
             rownames = items,
             colnames = "intrcpt")
      ))

      means_params_labels[[i]] <- means_struct
      means_params[[i]] <- list()
      means_params[[i]][[means_name]] <-
        matrix(dataList$sample.mean[[i]][items],
               nrow = p, ncol = 1L,
               dimnames = list(items, "intrcpt"))

      mean_labels <- c(means_struct[[means_name]])
      VCOV_means[[i]] <- list(dataList$VCOV_means[[i]])
      NVCOV_means[[i]] <- list(dataList$NVCOV_means[[i]])
      rownames(VCOV_means[[i]][[1L]]) <-
        colnames(VCOV_means[[i]][[1L]]) <- mean_labels
      rownames(NVCOV_means[[i]][[1L]]) <-
        colnames(NVCOV_means[[i]][[1L]]) <- mean_labels

      S_name <- paste0("S", subfix)
      cov_struct <- create_parameters(list(
        list(name = S_name,
             type = "matrix",
             dim = c(p, p),
             rownames = items,
             colnames = items,
             symmetric = TRUE)
      ))

      cov_params_labels[[i]] <- cov_struct
      cov_params[[i]] <- list()
      cov_params[[i]][[S_name]] <- dataList$sample.cov[[i]]
      dimnames(cov_params[[i]][[S_name]]) <- dimnames(cov_struct[[S_name]])

      S_labels <- c(cov_struct[[S_name]][lower.tri(cov_struct[[S_name]],
                                                   diag = !control$std.ov)])
      VCOV_cov[[i]] <- list(dataList$VCOV[[i]])
      NVCOV_cov[[i]] <- list(dataList$NVCOV[[i]])
      rownames(VCOV_cov[[i]][[1L]]) <-
        colnames(VCOV_cov[[i]][[1L]]) <- S_labels
      rownames(NVCOV_cov[[i]][[1L]]) <-
        colnames(NVCOV_cov[[i]][[1L]]) <- S_labels

      nobs_ij[[i]] <- dataList$nobs[[i]]
      M_group[[i]] <- means_name
      S_group[[i]] <- S_name
      taus_group[[i]] <- character(0L)

    }

  } else if(isTRUE(dataList$direct_fiml) || isTRUE(dataList$conditional_x)) {

    for(i in seq_len(ngroups)) {

      subfix <- if(ngroups < 2L) "" else paste0(".", dataList$group_label[i])

      means_params[[i]] <- list()
      means_params_labels[[i]] <- list()
      cov_params[[i]] <- list()
      cov_params_labels[[i]] <- list()
      VCOV_means[[i]] <- list()
      VCOV_cov[[i]] <- list()
      NVCOV_means[[i]] <- list()
      NVCOV_cov[[i]] <- list()
      M_group[[i]] <- character(0L)
      S_group[[i]] <- character(0L)
      taus_group[[i]] <- character(0L)
      nobs_ij[[i]] <- list()

      for(j in seq_along(dataList$direct_patterns[[i]])) {

        pattern <- dataList$direct_patterns[[i]][[j]]
        items <- pattern$observed_names
        p <- length(items)
        means_name <- paste0("means", subfix, ".pattern", j)
        S_name <- paste0("S", subfix, ".pattern", j)

        means_struct <- create_parameters(list(
          list(name = means_name,
               type = "matrix",
               dim = c(p, 1L),
               rownames = items,
               colnames = "intrcpt")
        ))
        cov_struct <- create_parameters(list(
          list(name = S_name,
               type = "matrix",
               dim = c(p, p),
               rownames = items,
               colnames = items,
               symmetric = TRUE)
        ))

        means_params_labels[[i]] <- c(means_params_labels[[i]], means_struct)
        cov_params_labels[[i]] <- c(cov_params_labels[[i]], cov_struct)
        means_params[[i]][[means_name]] <-
          matrix(pattern$means, ncol = 1L,
                 dimnames = list(items, "intrcpt"))
        cov_params[[i]][[S_name]] <- pattern$covariance
        dimnames(cov_params[[i]][[S_name]]) <- list(items, items)

        if(!isTRUE(dataList$conditional_x)) {
          mean_labels <- c(means_struct[[means_name]])
          S_labels <- c(cov_struct[[S_name]][lower.tri(cov_struct[[S_name]],
                                                       diag = TRUE)])
          VCOV_means[[i]][[j]] <- matrix(
            0, nrow = length(mean_labels), ncol = length(mean_labels),
            dimnames = list(mean_labels, mean_labels)
          )
          NVCOV_means[[i]][[j]] <- VCOV_means[[i]][[j]]
          VCOV_cov[[i]][[j]] <- matrix(
            0, nrow = length(S_labels), ncol = length(S_labels),
            dimnames = list(S_labels, S_labels)
          )
          NVCOV_cov[[i]][[j]] <- VCOV_cov[[i]][[j]]
        }

        M_group[[i]] <- c(M_group[[i]], means_name)
        S_group[[i]] <- c(S_group[[i]], S_name)
        nobs_ij[[i]][[j]] <- pattern$nobs

      }

    }

  } else if(isTRUE(dataList$fiml_moments)) {

    fit_moments <- dataList$fit_moments
    moment_param <- fit_moments@modelInfo$data_param
    moment_VCOV <- .fit_uncertainty(fit_moments)$vcov

    for(i in seq_len(ngroups)) {

      M_name <- moment_param$means_group[i]
      S_name <- moment_param$S_group[i]
      means_params[[i]] <- fit_moments@parameters[M_name]
      means_params_labels[[i]] <- fit_moments@modelInfo$trans[M_name]
      cov_params[[i]] <- fit_moments@parameters[S_name]
      cov_params_labels[[i]] <- fit_moments@modelInfo$trans[S_name]

      mean_labels <- fit_moments@modelInfo$parameters_labels[
        fit_moments@modelInfo$parameters_labels %in%
          c(fit_moments@modelInfo$trans[[M_name]])
      ]
      S_labels <- fit_moments@modelInfo$parameters_labels[
        fit_moments@modelInfo$parameters_labels %in%
          c(fit_moments@modelInfo$trans[[S_name]])
      ]

      VCOV_means[[i]] <- list(moment_VCOV[mean_labels, mean_labels,
                                          drop = FALSE])
      VCOV_cov[[i]] <- list(moment_VCOV[S_labels, S_labels, drop = FALSE])
      NVCOV_means[[i]] <- list(VCOV_means[[i]][[1L]]*dataList$nobs[[i]])
      NVCOV_cov[[i]] <- list(VCOV_cov[[i]][[1L]]*dataList$nobs[[i]])
      nobs_ij[[i]] <- dataList$nobs[[i]]
      M_group[[i]] <- M_name
      S_group[[i]] <- S_name
      taus_group[[i]] <- character(0L)

    }

  } else {

    for(i in seq_len(ngroups)) {

      means_params[[i]] <- dataList$fit_means[[i]]@parameters
      means_params_labels[[i]] <- dataList$fit_means[[i]]@modelInfo$trans
      VCOV_means[[i]] <- list(dataList$VCOV_means[[i]])
      NVCOV_means[[i]] <- list(
        VCOV_means[[i]][[1L]]*dataList$fit_means[[i]]@dataList$nobs
      )
      cov_params[[i]] <- dataList$fit_cov[[i]]@parameters
      cov_params_labels[[i]] <- dataList$fit_cov[[i]]@modelInfo$trans
      VCOV_cov[[i]] <- list(dataList$VCOV[[i]])
      NVCOV_cov[[i]] <- list(
        VCOV_cov[[i]][[1L]]*dataList$fit_cov[[i]]@dataList$nobs
      )
      nobs_ij[[i]] <- dataList$fit_cov[[i]]@dataList$nobs

      means_names <- names(means_params[[i]])
      cov_names <- names(cov_params[[i]])
      M_group[[i]] <- means_names[startsWith(means_names, "means")]
      S_group[[i]] <- cov_names[startsWith(cov_names, "S")]
      taus_group[[i]] <- cov_names[startsWith(cov_names, "taus")]

    }

  }

  #### Result ####

  result <- list(lambda_group = lambda_group,
                 alpha_group = alpha_group,
                 latent_means_group = latent_means_group,
                 B_group = B_group,
                 A_group = A_group,
                 Gamma_group = Gamma_group,
                 latent_slopes_group = latent_slopes_group,
                 slopes_group = slopes_group,
                 raw_slopes_group = raw_slopes_group,
                 delta_scales = delta_scales,
                 observed_group = observed_group,
                 structural_group = structural_group,
                 theta_group = theta_group,
                 sqrtvars_group = sqrtvars_group,
                 psi_group = psi_group,
                 latent_cov_group = latent_cov_group,
                 xtheta_group = xtheta_group,
                 xpsi_group = xpsi_group,
                 chol_blocks = chol_blocks,
                 model_group = model_group,
                 raw_cov_group = raw_cov_group,
                 nu_group = nu_group,
                 meanshat_group = meanshat_group,
                 delta_group = delta_group,
                 kappa_group = kappa_group,
                 tauhat_group = tauhat_group,
                 M_group = M_group,
                 S_group = S_group,
                 taus_group = taus_group,
                 means_params = means_params,
                 means_params_labels = means_params_labels,
                 cov_params = cov_params,
                 cov_params_labels = cov_params_labels,
                 VCOV_means = VCOV_means,
                 VCOV_cov = VCOV_cov,
                 NVCOV_means = NVCOV_means,
                 NVCOV_cov = NVCOV_cov,
                 nobs_ij = nobs_ij)

  return(result)

}
