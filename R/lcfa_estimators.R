# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) cov_params <- S_group <- M_group <- nobs_ij <- NULL

estimators_lcfa <- function(dataList, data_param, trans, control) {

  list2env(data_param, envir = environment())

  estimators <- list()
  k <- 1L
  total_nobs <- sum(unlist(dataList$nobs))

  #### CFA discrepancy functions ####

  for(i in seq_len(dataList$ngroups)) {

    if(!is.null(dataList$dwls_x)) {
      stats <- dataList$dwls_x[[i]]
      items <- dataList$item_label[[i]]
      predictors <- dataList$x_names[[i]]
      covariance <- trans[[model_group[i]]]
      cov_names <- outer(items, items, paste, sep = "~~")
      slope_names <- outer(items, predictors, paste, sep = "~")
      # Match by name: lavaan orders slopes differently for continuous and
      # ordinal responses. Both triangles refer to the same covariance label.
      coordinates <- c(setNames(c(covariance), c(cov_names)),
                       setNames(c(trans[[slopes_group[i]]]), c(slope_names)),
                       setNames(c(trans[[meanshat_group[i]]]), paste0(items, "~1")))
      if(.lcfa_has_thresholds(dataList)) {
        tau <- trans[[tauhat_group[i]]]
        coordinates <- c(coordinates, setNames(c(tau), rownames(tau)))
      }
      moment_names <- names(stats$observed)
      moment_index <- which(control$meanstructure | !endsWith(moment_names, "~1"))
      moment_names <- moment_names[moment_index]
      model <- unname(coordinates[moment_names])
      if(anyNA(model)) stop("Unmatched conditional DWLS statistic: ",
                            moment_names[which(is.na(model))[1L]])
      off_diagonal <- cov_names[row(covariance) != col(covariance)]
      estimators[[k]] <- list(
        estimator = if(.lcfa_has_thresholds(dataList)) "cfa_dwls_poly" else "cfa_dwls_x",
        parameters = list(model, trans[[observed_group[i]]][moment_index]),
        extra = list(weights = stats$weights[moment_index],
                     w = (dataList$nobs[[i]]-1L)/total_nobs,
                     off_diagonal = which(moment_names %in% off_diagonal)-1L,
                     moment_index = moment_index, group_index = i,
                     group_label = dataList$group_label[i], pattern_index = 1L,
                     role = "cfa", covariance_name = observed_group[i],
                     double_names = observed_group[i], matrix_names = observed_group[i])
      )
      if(.lcfa_has_thresholds(dataList)) {
        estimators[[k]]$extra$threshold_index <- which(moment_names %in% rownames(tau))-1L
        estimators[[k]]$extra$slope_index <- which(moment_names %in% slope_names)-1L
      }
      k <- k+1L
      next
    }

    if(.lcfa_has_thresholds(dataList)) {

      cfa_estimator <- switch(tolower(dataList$estimator),
                              uls = "cfa_dwls_poly",
                              dwls = "cfa_dwls_poly",
                              stop("Ordinal CFA currently supports uls or dwls."))

    } else {

      cfa_estimator <- switch(tolower(dataList$estimator),
                              uls = "cfa_dwls",
                              dwls = "cfa_dwls",
                              ml = "cfa_fml",
                              fml = "cfa_fml",
                              stop("Unknown estimator: ", dataList$estimator))

    }

    cov_params_i <- cov_params[[i]]
    cov_params_i <- cov_params_i[startsWith(names(cov_params_i), "S")]

    for(j in seq_along(cov_params_i)) {

      pick <- rownames(cov_params_i[[j]])
      S_group_ij <- S_group[[i]][[j]]
      M_group_ij <- M_group[[i]][[j]]
      p <- nrow(cov_params_i[[j]])

      #### Covariance weights ####

      if(control$estimator %in% c("uls", "ml", "fml")) {

        W_cov <- matrix(1, nrow = p, ncol = p)

      } else {

        sample_S_labels <- c(
          trans[[S_group_ij]][lower.tri(trans[[S_group_ij]],
                                        diag = !control$std.ov)]
        )
        covariance_weights <- lcfa_diagonal_weights(
          NVCOV = NVCOV_cov[[i]][[j]],
          labels = sample_S_labels,
          object_name = "sample covariance/correlation statistic"
        )

        W_cov <- matrix(0, nrow = p, ncol = p)
        W_cov[lower.tri(W_cov, diag = !control$std.ov)] <-
          covariance_weights
        W_cov[upper.tri(W_cov)] <- t(W_cov)[upper.tri(W_cov)]

      }

      model_covariance <- c(trans[[model_group[i]]][pick, pick])
      sample_covariance <- c(trans[[S_group_ij]])
      contribution_weight <- nobs_ij[[i]][[j]]/total_nobs

      if(.lcfa_has_thresholds(dataList)) {

        model_thresholds <- c(trans[[tauhat_group[i]]])
        sample_thresholds <- lcfa_order_thresholds(
          threshold_blocks = trans[taus_group[[i]]],
          model_tau = dataList$model[[i]]$tau
        )

        if(length(model_thresholds) != length(sample_thresholds)) {
          stop("Model-implied and sample thresholds have different lengths.")
        }

        if(control$estimator == "uls") {

          w_thresholds <- rep(1, length(sample_thresholds))

        } else {

          w_thresholds <- lcfa_diagonal_weights(
            NVCOV = NVCOV_cov[[i]][[j]],
            labels = sample_thresholds,
            object_name = "sample threshold statistic"
          )

        }

        estimators[[k]] <- list(
          estimator = cfa_estimator,
          parameters = list(model_covariance,
                            sample_covariance,
                            model_thresholds,
                            sample_thresholds),
          extra = list(W = W_cov,
                       w = contribution_weight,
                       w_thresholds = w_thresholds,
                       q = nrow(trans[[psi_group[i]]]),
                       p = p,
                       n = nobs_ij[[i]][[j]],
                       group_index = i,
                       group_label = dataList$group_label[i],
                       pattern_index = j,
                       role = "cfa",
                       covariance_name = S_group_ij,
                       double_names = S_group_ij,
                       matrix_names = S_group_ij)
        )

      } else {

        model_means <- c(trans[[meanshat_group[i]]][pick, , drop = FALSE])
        sample_means <- c(trans[[M_group_ij]])

        if(isTRUE(dataList$conditional_x)) {
          x_stats <- dataList$x_patterns[[i]][[j]]
          estimators[[k]] <- list(
            estimator = "cfa_fml_x",
            parameters = list(model_covariance, sample_covariance, model_means,
                              sample_means, c(trans[[slopes_group[i]]][pick, , drop = FALSE])),
            extra = list(p = p, w = contribution_weight, n = nobs_ij[[i]][[j]],
                         mean_x = x_stats$mean_x, Sxx = x_stats$Sxx, Syx = x_stats$Syx,
                         group_index = i, group_label = dataList$group_label[i],
                         pattern_index = j, role = "cfa", covariance_name = S_group_ij,
                         means_name = M_group_ij, double_names = S_group_ij,
                         matrix_names = c(S_group_ij, M_group_ij))
          )
          k <- k+1L
          next
        }

        if(control$estimator == "uls") {

          w_means <- rep(1, p)

        } else if(control$estimator == "dwls") {

          w_means <- lcfa_diagonal_weights(
            NVCOV = NVCOV_means[[i]][[j]],
            labels = sample_means,
            zero_allowed = TRUE,
            object_name = "sample mean statistic"
          )

        } else {

          w_means <- rep(1, p)

        }

        estimators[[k]] <- list(
          estimator = cfa_estimator,
          parameters = list(model_covariance,
                            sample_covariance,
                            model_means,
                            sample_means),
          extra = list(W = W_cov,
                       w = contribution_weight,
                       w_means = w_means,
                       q = nrow(trans[[psi_group[i]]]),
                       p = p,
                       n = nobs_ij[[i]][[j]],
                       group_index = i,
                       group_label = dataList$group_label[i],
                       pattern_index = j,
                       role = "cfa",
                       covariance_name = S_group_ij,
                       means_name = M_group_ij,
                       double_names = S_group_ij,
                       matrix_names = c(S_group_ij, M_group_ij))
        )

      }

      k <- k+1L

    }

  }

  #### Penalties ####

  if(control$reg) {

    for(i in seq_len(dataList$ngroups)) {

      lower_indices <- which(lower.tri(trans[[psi_group[i]]], diag = TRUE))
      estimators[[k]] <- list(estimator = "logdetR",
                              parameters = psi_group[i],
                              extra = list(lower_indices = lower_indices-1L,
                                           p = nrow(trans[[psi_group[i]]]),
                                           logdetw = control$penalties$logdet$w,
                                           group_index = i,
                                           group_label = dataList$group_label[i],
                                           pattern_index = NA_integer_,
                                           role = "penalty",
                                           double_names = "logdetR psi"))
      k <- k+1L

      lower_indices <- which(lower.tri(trans[[theta_group[i]]], diag = TRUE))
      estimators[[k]] <- list(estimator = "logdetR",
                              parameters = theta_group[i],
                              extra = list(lower_indices = lower_indices-1L,
                                           p = nrow(trans[[theta_group[i]]]),
                                           logdetw = control$penalties$logdet$w,
                                           group_index = i,
                                           group_label = dataList$group_label[i],
                                           pattern_index = NA_integer_,
                                           role = "penalty",
                                           double_names = "logdetR theta"))
      k <- k+1L

    }

  }

  control_estimator <- create_estimators(estimators = estimators,
                                         structures = trans)

  #### Result ####

  return(control_estimator)

}
