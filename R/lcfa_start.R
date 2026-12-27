# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) {
  Gamma_group <- structural_group <- chol_blocks <- NULL
  cov_params <- means_params <- delta_scales <- delta_group <- NULL
}

start_lcfa <- function(dataList, data_param, param, trans,
                       fixed, fixed_values_list, control) {

  if(!is.null(control$fitted_start)) {
    start <- .lcfa_cholesky_starts(control$fitted_start, data_param$chol_blocks)
    return(list(start[names(param)]))
  }

  list2env(data_param, envir = environment())

  init_param <- vector("list", length = control$rstarts)

  for(rs in seq_len(control$rstarts)) {

    init_param[[rs]] <- list()

    for(i in seq_len(dataList$ngroups)) {

      p <- dataList$nitems[[i]]
      q <- dataList$nfactors[[i]]

      #### Factor loadings ####

      # init_param[[rs]][[lambda_group[i]]] <- rorth(p, q)
      # dimnames(init_param[[rs]][[lambda_group[i]]]) <-
      #   dimnames(trans[[lambda_group[i]]])
      # init_param[[rs]][[lambda_group[i]]][fixed[[lambda_group[i]]]] <-
      #   fixed_values_list[[lambda_group[i]]]

      S <- dataList$sample.cov[[i]]
      smc <- diag(S)-1/diag(approx_Hinv(S))
      S_reduced <- S
      diag(S_reduced) <- smc
      eig <- eigen(S_reduced, symmetric = TRUE)
      values <- pmax(eig$values[seq_len(q)], .Machine$double.eps)

      if(control$orth.lambda) {

        lambda <- eig$vectors[, seq_len(q), drop = FALSE]%*%
          diag(sqrt(values), nrow = q)
        lambda <- lambda+
          matrix(rnorm(p*q, sd = 0.01), nrow = p, ncol = q)
        lambda <- orth(lambda)%*%
          diag(sqrt(colSums(lambda*lambda)), nrow = q)

      } else {

        lambda <- eig$vectors[, seq_len(q), drop = FALSE]%*%
          diag(sqrt(values), nrow = q)
        lambda <- lambda+
          matrix(rnorm(p*q, sd = 0.01), nrow = p, ncol = q)

      }

      #### Scale-aware latent variances ####

      latent_variance_start <- rep(1, q)

      lambda_numeric <- matrix(suppressWarnings(as.numeric(dataList$model[[i]]$lambda)), p, q)
      psi_numeric <- matrix(suppressWarnings(as.numeric(dataList$model[[i]]$psi)), q, q)

      for(k in seq_len(q)) {

        fixed_psi_variance <- psi_numeric[k, k]
        if(is.finite(fixed_psi_variance) && fixed_psi_variance > 0) {
          latent_variance_start[k] <- fixed_psi_variance
        }

        fixed_loadings <- which(is.finite(lambda_numeric[, k]) & lambda_numeric[, k] != 0)
        if(length(fixed_loadings)) {
          marker <- fixed_loadings[1L]
          marker_loading <- lambda_numeric[marker, k]
          # Eigenvector signs are arbitrary. Orient the whole column before
          # replacing the marker loading with its fixed value.
          if(lambda[marker, k]*marker_loading < 0) lambda[, k] <- -lambda[, k]

          if(!dataList$positive && !is.finite(fixed_psi_variance)) {
            marker_variance <- S[marker, marker]
            marker_common_variance <- smc[marker]
            if(!is.finite(marker_common_variance)) marker_common_variance <- 0.5*marker_variance
            marker_common_variance <- min(max(marker_common_variance, 0.05*marker_variance),
                                          0.95*marker_variance)
            latent_variance_start[k] <- marker_common_variance/(marker_loading^2)
          }
        }

        if(!length(fixed_loadings) && !is.null(dataList$dwls_x) && dataList$ngroups > 1L) {
          # A shared regression coefficient needs the same starting factor
          # orientation in each group, including when std.lv fixes its scale.
          anchors <- which(is.na(lambda_numeric[, k]))
          if(length(anchors) && lambda[anchors[1L], k] < 0) lambda[, k] <- -lambda[, k]
        }
        if(!is.finite(latent_variance_start[k]) || latent_variance_start[k] <= 0) {
          latent_variance_start[k] <- 1
        }
        lambda[, k] <- lambda[, k]/sqrt(latent_variance_start[k])

      }

      init_param[[rs]][[lambda_group[i]]] <- lambda
      dimnames(init_param[[rs]][[lambda_group[i]]]) <-
        dimnames(trans[[lambda_group[i]]])
      init_param[[rs]][[lambda_group[i]]][fixed[[lambda_group[i]]]] <-
        fixed_values_list[[lambda_group[i]]]

      A_start <- NULL

      if(isTRUE(dataList$conditional_x)) {
        nm <- Gamma_group[i]
        init_param[[rs]][[nm]] <- matrix(0, nrow = q, ncol = length(dataList$x_names[[i]]),
                                         dimnames = dimnames(trans[[nm]]))
        init_param[[rs]][[nm]][fixed[[nm]]] <- fixed_values_list[[nm]]
      }

      if(structural_group[i]) {
        init_param[[rs]][[B_group[i]]] <-
          matrix(0, nrow = q, ncol = q,
                 dimnames = dimnames(trans[[B_group[i]]]))
        init_param[[rs]][[B_group[i]]][fixed[[B_group[i]]]] <-
          fixed_values_list[[B_group[i]]]

        B_start <- init_param[[rs]][[B_group[i]]]
        A_start <- tryCatch(
          solve(diag(q)-B_start),
          error = function(e) NULL
        )

        if(is.null(A_start) || any(!is.finite(A_start))) {
          stop("The initial structural coefficient matrix produces a ",
               "singular I-B matrix.")
        }
      }

      #### Covariance matrices ####

      if(dataList$positive) {

        for(nm in c(xtheta_group[i], xpsi_group[i])) {
          block <- chol_blocks[[nm]]
          covariance <- block$covariance
          if(length(block$positions)) {
            # Zero log pivots and lower entries start at an identity matrix
            # scaled by any fixed variances.
            init_param[[rs]][[nm]] <-
              setNames(numeric(length(block$positions)), names(trans[[nm]]))
            v <- block$variances
            v[is.na(v)] <- 1
            init_param[[rs]][[covariance]] <- diag(v, nrow = length(v))
            dimnames(init_param[[rs]][[covariance]]) <- dimnames(block$target)
          } else {
            init_param[[rs]][[covariance]] <- param[[covariance]]
            storage.mode(init_param[[rs]][[covariance]]) <- "double"
          }
        }

      } else {

        latent_cov_start <- diag(latent_variance_start, nrow = q)

        if(structural_group[i]) {
          I_minus_B <- diag(q)-B_start
          psi_start <-
            I_minus_B%*%latent_cov_start%*%t(I_minus_B)
        } else {
          psi_start <- latent_cov_start
        }

        init_param[[rs]][[psi_group[i]]] <- psi_start
        dimnames(init_param[[rs]][[psi_group[i]]]) <-
          dimnames(trans[[psi_group[i]]])
        init_param[[rs]][[psi_group[i]]][fixed[[psi_group[i]]]] <-
          fixed_values_list[[psi_group[i]]]

        lambda <- init_param[[rs]][[lambda_group[i]]]
        psi <- init_param[[rs]][[psi_group[i]]]
        latent_cov <- psi

        if(structural_group[i]) {
          latent_cov <- A_start%*%psi%*%t(A_start)
        }

        common_variance <- rowSums((lambda%*%latent_cov)*lambda)

        init_param[[rs]][[theta_group[i]]] <-
          diag(diag(S)-common_variance)
        dimnames(init_param[[rs]][[theta_group[i]]]) <-
          dimnames(trans[[theta_group[i]]])
        init_param[[rs]][[theta_group[i]]][fixed[[theta_group[i]]]] <-
          fixed_values_list[[theta_group[i]]]

        if(!control$deltaparam) {

          diag_indices <- seq.int(1L, p*p, by = p+1L)
          free_diag <- !(diag_indices %in% fixed[[theta_group[i]]])
          theta_diag <- diag(init_param[[rs]][[theta_group[i]]])
          minimum_variance <- pmax(0.05*diag(S),
                                   sqrt(.Machine$double.eps))
          theta_diag[free_diag] <- pmax(theta_diag[free_diag],
                                        minimum_variance[free_diag])
          diag(init_param[[rs]][[theta_group[i]]]) <- theta_diag

          init_param[[rs]][[sqrtvars_group[i]]] <- setNames(
            rep(0, p),
            names(trans[[sqrtvars_group[i]]])
          )
          init_param[[rs]][[sqrtvars_group[i]]][free_diag] <-
            sqrt(theta_diag[free_diag])

        }

      }

      #### Observed and latent intercepts ####

      if(dataList$cor == "pearson") {

        if(isTRUE(dataList$sample_stats_only) || !is.null(dataList$dwls_x)) {
          init_means <- dataList$sample.mean[[i]][dataList$item_label[[i]]]
        } else {
          init_means <- colMeans(dataList$data_per_group[[i]], na.rm = TRUE)
        }

      } else {

        init_means <- rep(0, p)

      }

      init_param[[rs]][[nu_group[i]]] <-
        matrix(init_means, ncol = 1L,
               dimnames = dimnames(trans[[nu_group[i]]]))
      init_param[[rs]][[nu_group[i]]][fixed[[nu_group[i]]]] <-
        fixed_values_list[[nu_group[i]]]

      init_param[[rs]][[alpha_group[i]]] <-
        matrix(0, nrow = q, ncol = 1L,
               dimnames = dimnames(trans[[alpha_group[i]]]))
      init_param[[rs]][[alpha_group[i]]][fixed[[alpha_group[i]]]] <-
        fixed_values_list[[alpha_group[i]]]

      #### Unstandardized ordinal thresholds ####

      if(.lcfa_has_thresholds(dataList)) {

        initial_kappas <- if(!is.null(dataList$dwls_x)) {
          dataList$dwls_x[[i]]$thresholds[rownames(dataList$model[[i]]$tau)]
        } else {
          lcfa_order_thresholds(threshold_blocks = cov_params[[i]][taus_group[[i]]],
                                model_tau = dataList$model[[i]]$tau)
        }

        init_param[[rs]][[kappa_group[i]]] <-
          matrix(initial_kappas,
                 nrow = nrow(trans[[kappa_group[i]]]),
                 ncol = ncol(trans[[kappa_group[i]]]),
                 dimnames = dimnames(trans[[kappa_group[i]]]))
        init_param[[rs]][[kappa_group[i]]][fixed[[kappa_group[i]]]] <-
          fixed_values_list[[kappa_group[i]]]

      }

      #### Optional free sample statistics ####

      if(!is.null(dataList$dwls_x)) {
        init_param[[rs]][[observed_group[i]]] <- dataList$dwls_x[[i]]$observed
      }

      for(nm in intersect(S_group[[i]], names(param))) {
        init_param[[rs]][[nm]] <- cov_params[[i]][[nm]]
      }

      for(nm in intersect(M_group[[i]], names(param))) {
        init_param[[rs]][[nm]] <- means_params[[i]][[nm]]
      }

      for(nm in intersect(taus_group[[i]], names(param))) {
        init_param[[rs]][[nm]] <- cov_params[[i]][[nm]]
      }

      #### Delta parameterization ####

      if(control$deltaparam) {
        init_param[[rs]][[delta_group[i]]] <-
          matrix(1, nrow = p, ncol = 1L,
                 dimnames = dimnames(trans[[delta_group[i]]]))
        if(delta_scales[i]) {
          nm <- delta_group[i]
          init_param[[rs]][[nm]][fixed[[nm]]] <- fixed_values_list[[nm]]
        }
      }

    }

  }

  #### Result ####

  return(init_param)

}
