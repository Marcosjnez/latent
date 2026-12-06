# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

#### Display labels for substantive groups ####

lcfa_group_display_labels <- function(fit) {

  labels <- as.character(fit@dataList$group_label)

  if(length(labels) == 1L && (is.na(labels) || labels == "")) {
    labels <- "group1"
  }

  empty <- is.na(labels) | labels == ""
  labels[empty] <- paste0("group", which(empty))

  #### Result ####

  return(labels)

}

#### Extract estimator-level fit components ####

lcfa_fit_components <- function(fit) {

  controls <- fit@modelInfo$control_estimator
  outputs <- tryCatch(
    fit@Optim$outputs$estimators$doubles,
    error = function(e) NULL
  )

  if(is.null(outputs) || length(outputs) != length(controls)) {
    stop("Estimator outputs are unavailable or do not match the fitted model.")
  }

  result <- vector("list", length(controls))

  infer_group <- function(control) {

    group_index <- control$group_index

    if(is.numeric(group_index) &&
       length(group_index) == 1L &&
       is.finite(group_index) &&
       group_index >= 1L &&
       group_index <= fit@dataList$ngroups) {
      return(as.integer(group_index))
    }

    if(fit@dataList$ngroups == 1L) {
      return(1L)
    }

    covariance_name <- control$covariance_name

    if(!is.null(covariance_name)) {

      suffixes <- paste0(".", fit@dataList$group_label)
      matched <- which(vapply(
        suffixes,
        FUN = \(suffix) grepl(suffix, covariance_name, fixed = TRUE),
        FUN.VALUE = logical(1L)
      ))

      if(length(matched) == 1L) {
        return(matched)
      }

    }

    return(NA_integer_)

  }

  for(i in seq_along(controls)) {

    control <- controls[[i]]
    values <- as.numeric(outputs[[i]])
    role <- control$role

    if(is.null(role)) {
      role <- if(startsWith(control$estimator, "cfa")) {
        "cfa"
      } else {
        "penalty"
      }
    }

    group_index <- infer_group(control)

    if(is.na(group_index)) {
      stop("The substantive group of estimator ", i,
           " could not be identified. Add group_index metadata when the ",
           "estimator is constructed.")
    }

    component <- list(
      estimator = control$estimator,
      role = role,
      group_index = group_index,
      group_label = fit@dataList$group_label[group_index],
      pattern_index = control$pattern_index,
      covariance_name = control$covariance_name,
      means_name = control$means_name,
      values = values
    )

    if(identical(role, "cfa")) {

      if(length(values) < 7L) {
        stop("CFA estimator ", i,
             " did not return the expected seven fit components.")
      }

      component$fit <- setNames(
        values[seq_len(7L)],
        c("loss", "loss_base", "loss_sat",
          "loglik", "loglik_base", "loglik_sat",
          "penalty")
      )

      if(control$estimator %in% c("cfa_dwls", "cfa_dwls_poly", "cfa_dwls_x")) {
        # The estimator returns the independence discrepancy before group weighting.
        component$fit["loss_base"] <- control$w*component$fit["loss_base"]
        component$fit[c("loglik", "loglik_base", "loglik_sat")] <- NA_real_
      }

    } else {

      component$fit <- c(
        loss = 0,
        loss_base = 0,
        loss_sat = 0,
        loglik = 0,
        loglik_base = 0,
        loglik_sat = 0,
        penalty = if(length(values) > 0L) values[1L] else 0
      )

    }

    result[[i]] <- component

  }

  #### Result ####

  return(result)

}

#### Saturated incomplete-data model for direct FIML fit statistics ####

lcfa_direct_h1 <- function(fit) {

  if(!isTRUE(fit@dataList$direct_fiml)) {

    #### Result ####

    return(NULL)

  }

  control <- list(
    rstarts = 1L,
    cores = 1L,
    print = FALSE
  )

  group <- if(fit@dataList$ngroups > 1L) {
    fit@dataList$group
  } else {
    NULL
  }

  result <- lmvnorm(
    data = fit@dataList$data,
    group = group,
    variables = fit@dataList$item_label,
    se = FALSE,
    do.fit = TRUE,
    message = FALSE,
    control = control
  )

  if(!isTRUE(result@Optim$convergence) ||
     !is.finite(result@Optim$f)) {
    stop("The saturated incomplete-data H1 model did not converge.")
  }

  #### Result ####

  return(result)

}

lmvnorm_loglik_by_group <- function(fit) {

  outputs <- fit@Optim$outputs$estimators$doubles
  pattern_counts <- lengths(fit@dataList$patterns)
  result <- numeric(length(pattern_counts))

  offset <- 0L

  for(i in seq_along(pattern_counts)) {

    count <- pattern_counts[i]
    index <- offset+seq_len(count)

    result[i] <- sum(vapply(
      outputs[index],
      FUN = \(x) as.numeric(x[[2L]]),
      FUN.VALUE = numeric(1L)
    ))

    offset <- offset+count

  }

  names(result) <- if(length(result) > 1L) {
    fit@dataList$group_label
  } else {
    "group1"
  }

  #### Result ####

  return(result)

}

#### Independence-model log-likelihood ####

lcfa_independence_loglik <- function(fit) {

  ngroups <- fit@dataList$ngroups
  result <- numeric(ngroups)

  for(i in seq_len(ngroups)) {

    if(isTRUE(fit@dataList$direct_fiml)) {

      X <- fit@dataList$data_per_group[[i]]
      design <- NULL
      if(isTRUE(fit@dataList$conditional_x)) {
        rows <- lcfa_group_rows(data = fit@dataList$data, group = fit@dataList$group,
                                group_label = fit@dataList$group_label, i = i,
                                ngroups = ngroups)
        design <- cbind(1, as.matrix(fit@dataList$data[
          rows, fit@dataList$x_names[[i]], drop = FALSE
        ]))
      }
      loglik <- 0

      for(j in seq_len(ncol(X))) {

        x <- X[[j]]
        observed <- is.finite(x)
        x <- x[observed]

        if(length(x) < 2L) {
          loglik <- NA_real_
          break
        }

        residuals <- if(is.null(design)) {
          x-mean(x)
        } else {
          stats::lm.fit(design[observed, , drop = FALSE], x)$residuals
        }
        variance <- mean(residuals^2)

        if(!is.finite(variance) || variance <= 0) {
          loglik <- NA_real_
          break
        }

        loglik <- loglik-0.5*length(x)*(log(2*pi)+log(variance)+1)

      }

      result[i] <- loglik

    } else {

      S <- fit@dataList$sample.cov[[i]]
      n <- fit@dataList$nobs[[i]]
      variances <- diag(S)

      if(any(!is.finite(variances)) ||
         any(variances <= 0)) {
        result[i] <- NA_real_
      } else {
        result[i] <- -0.5*n*sum(
          log(2*pi)+log(variances)+1
        )
      }

    }

  }

  names(result) <- lcfa_group_display_labels(fit)

  #### Result ####

  return(result)

}

#### Aggregate fit components by substantive group ####

lcfa_fit_matrix <- function(fit, compute_h1 = TRUE) {

  components <- lcfa_fit_components(fit)
  group_labels <- lcfa_group_display_labels(fit)
  rows <- c("loss", "loss_base", "loss_sat",
            "loglik", "loglik_base", "loglik_sat",
            "penalty")

  result <- matrix(
    0,
    nrow = length(rows),
    ncol = fit@dataList$ngroups,
    dimnames = list(rows, group_labels)
  )

  missing_value <- matrix(
    FALSE,
    nrow = length(rows),
    ncol = fit@dataList$ngroups,
    dimnames = dimnames(result)
  )

  for(component in components) {

    group_index <- component$group_index

    for(row in rows) {

      value <- component$fit[[row]]

      if(!is.finite(value)) {
        missing_value[row, group_index] <- TRUE
      } else {
        result[row, group_index] <-
          result[row, group_index]+value
      }

    }

  }

  result[missing_value] <- NA_real_

  likelihood_model <- fit@dataList$estimator %in%
    c("ml", "fml")

  total_nobs <- sum(unlist(fit@dataList$nobs))
  if(likelihood_model) {

    if(!isTRUE(fit@dataList$conditional_x) || isTRUE(fit@dataList$direct_fiml)) {
      result["loglik_base", ] <- lcfa_independence_loglik(fit)
    }

    if(isTRUE(fit@dataList$direct_fiml) && isTRUE(fit@dataList$conditional_x)) {
      # The scaffold fits the saturated regression and residual covariance
      # jointly across response-missingness patterns in each group.
      result["loglik_sat", ] <- fit@dataList$LAV@h1$logl$loglik.group
    } else if(isTRUE(fit@dataList$direct_fiml)) {

      # The saturated model has one distribution per group across all patterns.
      result["loglik_sat", ] <- NA_real_
      h1 <- if(compute_h1) tryCatch(
        lcfa_direct_h1(fit),
        error = function(e) {
          warning("The saturated incomplete-data model could not be fitted: ",
                  conditionMessage(e))
          NULL
        }
      )

      if(!is.null(h1)) {
        result["loglik_sat", ] <-
          lmvnorm_loglik_by_group(h1)
      }

    }

    # Convert reference log-likelihoods to the optimizer's discrepancy scale.
    result["loss_base", ] <- result["loss", ] +
      2*(result["loglik", ]-result["loglik_base", ])/total_nobs
    result["loss_sat", ] <- result["loss", ] +
      2*(result["loglik", ]-result["loglik_sat", ])/total_nobs

  }

  result <- rbind(
    result,
    penalized_loss =
      result["loss", ]+result["penalty", ],
    penalized_loglik =
      result["loglik", ]-total_nobs/2*result["penalty", ]
  )

  overall <- vapply(
    seq_len(nrow(result)),
    FUN = \(i) {
      x <- result[i, ]
      if(any(!is.finite(x))) NA_real_ else sum(x)
    },
    FUN.VALUE = numeric(1L)
  )

  result <- cbind(result, overall = overall)

  #### Result ####

  return(result)

}

#### Model residuals ####

lcfa_residuals <- function(fit) {

  data_param <- fit@dataList$data_param
  group_labels <- lcfa_group_display_labels(fit)
  result <- vector("list", fit@dataList$ngroups)
  names(result) <- group_labels
  conditional <- isTRUE(fit@dataList$conditional_x)
  dwls_x <- fit@dataList$dwls_x
  if(conditional && !length(dwls_x)) {
    h1 <- lavaan::lavInspect(fit@dataList$LAV, "h1",
                             drop.list.single.group = FALSE)
  }

  for(i in seq_len(fit@dataList$ngroups)) {

    model_name <- data_param$model_group[i]
    meanshat_name <- data_param$meanshat_group[i]

    model_cov <- fit@transformed_pars[[model_name]]
    sample_cov <- fit@dataList$sample.cov[[i]]
    if(length(dwls_x)) {
      sample_cov <- dwls_x[[i]]$cov[rownames(model_cov), colnames(model_cov), drop = FALSE]
    } else if(conditional) {
      items <- rownames(model_cov)
      sample_cov <- h1[[i]]$res.cov[items, items, drop = FALSE]
    }

    covariance <- sample_cov-model_cov
    dimnames(covariance) <- dimnames(model_cov)

    means <- NULL
    thresholds <- NULL

    if(fit@dataList$cor == "pearson" &&
       isTRUE(fit@dataList$meanstructure)) {

      sample_mean <- fit@dataList$sample.mean[[i]]
      if(length(dwls_x)) {
        sample_mean <- dwls_x[[i]]$means
      } else if(conditional) {
        sample_mean <- h1[[i]]$res.int
      }
      model_mean <- c(fit@transformed_pars[[meanshat_name]])
      names(model_mean) <- rownames(fit@transformed_pars[[meanshat_name]])
      means <- sample_mean[names(model_mean)]-model_mean

    }

    if(.lcfa_has_thresholds(fit@dataList)) {

      tauhat_name <- data_param$tauhat_group[i]
      model_thresholds <- c(fit@transformed_pars[[tauhat_name]])
      names(model_thresholds) <- rownames(
        fit@transformed_pars[[tauhat_name]]
      )

      sample_thresholds <- if(length(dwls_x)) {
        dwls_x[[i]]$thresholds[names(model_thresholds)]
      } else {
        lcfa_order_thresholds(
          threshold_blocks = fit@transformed_pars[data_param$taus_group[[i]]],
          model_tau = fit@dataList$model[[i]]$tau
        )
      }
      names(sample_thresholds) <- names(model_thresholds)
      thresholds <- sample_thresholds-model_thresholds

    }

    result[[i]] <- list(
      covariance = covariance,
      means = means,
      thresholds = thresholds
    )
    if(conditional) {
      slopes <- fit@transformed_pars[[data_param$slopes_group[i]]]
      sample_slopes <- if(length(dwls_x)) dwls_x[[i]]$slopes else h1[[i]]$res.slopes
      result[[i]]$slopes <- sample_slopes[
        rownames(slopes), colnames(slopes), drop = FALSE
      ]-slopes
    }

  }

  #### Result ####

  return(result)

}

#### Parameter table ####

lcfa_parameter_table <- function(fit) {

  labels <- fit@modelInfo$parameters_labels
  estimates <- fit@Optim$parameters
  names(estimates) <- labels

  standard_errors <- tryCatch(
    fit@Optim$SE$se,
    error = function(e) NULL
  )

  if(is.null(standard_errors) ||
     length(standard_errors) != length(labels)) {

    standard_errors <- tryCatch(
      se(fit, parameters = labels, digits = NULL)$se,
      error = function(e) {
        warning("Standard errors could not be computed: ",
                conditionMessage(e))
        setNames(rep(NA_real_, length(labels)), labels)
      }
    )

  }

  if(is.null(names(standard_errors))) {
    names(standard_errors) <- labels
  }

  standard_errors <- standard_errors[labels]
  z <- estimates/standard_errors
  z[!is.finite(z) | standard_errors <= 0] <- NA_real_
  pvalue <- 2*stats::pnorm(-abs(z))

  result <- data.frame(
    label = labels,
    estimate = as.numeric(estimates),
    se = as.numeric(standard_errors),
    z = as.numeric(z),
    pvalue = as.numeric(pvalue),
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  #### Result ####

  return(result)

}
