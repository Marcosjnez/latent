# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

#### Function to create the dataList ####

create_lcfa_dataList <- function(data = NULL, model = NULL, cor = "pearson",
                                 estimator = "ml", ordered = FALSE,
                                 group = NULL, sample.cov = NULL,
                                 sample.mean = NULL, sample.nobs = NULL,
                                 positive = FALSE, penalties = TRUE,
                                 missing = "pairwise.complete.obs",
                                 std.lv = TRUE, std.ov = FALSE,
                                 se = "standard", message = FALSE,
                                 likelihood = NULL, meanstructure = TRUE,
                                 args = NULL, control = NULL,
                                 control.moments = NULL,
                                 ...) {

  cor <- tolower(cor)
  estimator <- tolower(estimator)
  se_type <- match.arg(tolower(se), c("standard", "robust"))
  missing <- tolower(missing)

  control.moments <- normalize_control_moments(control.moments)

  sample_stats_only <- is.null(data)
  dots <- list(...)

  #### Groups ####

  if(sample_stats_only) {

    if(!is.null(group)) {
      stop("group cannot be used when data is NULL; provide sample.cov as a list for multiple groups")
    }

    if(is.data.frame(sample.cov)) {
      sample.cov <- as.matrix(sample.cov)
    }

    if(!is.list(sample.cov)) {
      sample.cov <- list(sample.cov)
    }

    ngroups <- length(sample.cov)

    if(ngroups < 1L) {
      stop("sample.cov must contain at least one covariance matrix")
    }

    group_label <- names(sample.cov)

    if(is.null(group_label)) {
      group_label <- rep("", ngroups)
    }

    if(ngroups == 1L) {

      group_label <- ""

    } else {

      empty <- is.na(group_label) | group_label == ""
      group_label[empty] <- as.character(which(empty))

      if(anyDuplicated(group_label)) {
        stop("sample.cov must have unique group names when supplied as a named list")
      }

      names(sample.cov) <- group_label

    }

  } else if(is.null(group)) {

    ngroups <- 1L
    group_label <- ""

  } else {

    if(!group %in% colnames(data)) {
      stop("The grouping variable is not present in data")
    }

    if(anyNA(data[[group]])) {
      stop("The grouping variable cannot contain missing values")
    }

    group_label <- unique(as.character(data[[group]]))

    if(any(group_label == "")) {
      stop("Group labels must be non-empty")
    }

    if(length(dots$group.label)) {
      requested <- as.character(dots$group.label)
      if(anyDuplicated(requested) || !all(requested %in% group_label)) {
        stop("group.label must identify distinct groups present in the data.")
      }
      group_label <- requested
      data <- data[data[[group]] %in% group_label, , drop = FALSE]
    }
    ngroups <- length(group_label)

  }

  regressions <- .lcfa_regressions(model, ngroups)
  structural_model <- regressions$structural
  x_names <- regressions$x_names
  conditional_x <- any(lengths(x_names) > 0L)
  conditional_ls <- conditional_x && estimator %in% c("uls", "dwls")
  conditional_yule <- conditional_ls && cor == "yule"
  has_thresholds <- cor == "poly" || conditional_yule
  if(conditional_x) {
    if(any(lengths(x_names) == 0L)) {
      stop("The conditional multigroup model requires a predictor in each group. ",
           "Use a fixed-zero path (for example, 'factor ~ 0*age') ",
           "in a group without an estimated predictor effect.")
    }
    if(conditional_ls) {
      if(estimator == "uls" && !is.null(dots$WLS.V)) {
        supplied <- dots$WLS.V
        if(!is.list(supplied)) supplied <- list(supplied)
        identity_weights <- vapply(supplied, function(W) {
          W <- as.matrix(W)
          is.numeric(W) && nrow(W) == ncol(W) && isTRUE(all(W == diag(nrow(W))))
        }, logical(1L))
        if(length(supplied) != ngroups || !all(identity_weights)) {
          stop("Conditional ULS requires an identity WLS.V per group. Use DWLS for custom diagonal weights.")
        }
      }
      if(!missing %in% c("pairwise.complete.obs", "complete.obs", "na.or.complete", "all.obs")) {
        stop("Conditional least squares supports pairwise.complete.obs or complete.obs for missing outcomes.")
      }
    } else {
      if(cor != "pearson" || !estimator %in% c("ml", "fml") || likelihood != "normal") {
        stop("Observed exogenous predictors require normal ML for continuous outcomes, ULS, or DWLS.")
      }
      if(se_type == "robust") stop("Conditional ML currently provides information standard errors.")
    }
    if(isFALSE(dots$fixed.x) || isFALSE(dots$conditional.x)) {
      stop("Observed exogenous predictors require fixed.x = TRUE and conditional.x = TRUE.")
    }
  }
  item_names <- extract_item_names_lavaan(model, ngroups = ngroups)

  for(i in seq_len(ngroups)) {
    if(length(item_names[[i]]) == 0L) {
      stop("No observed variables were identified for group ", i)
    }
  }

  #### Raw data ####

  if(!sample_stats_only) {

    keep <- rep(FALSE, nrow(data))
    missing_x <- 0L

    for(i in seq_len(ngroups)) {

      group_i <- lcfa_group_rows(data = data,
                                 group = group,
                                 group_label = group_label,
                                 i = i,
                                 ngroups = ngroups)
      items_i <- item_names[[i]]

      observed <- rowSums(!is.na(data[group_i, items_i, drop = FALSE]))
      if(conditional_ls && missing == "all.obs" && any(observed < length(items_i))) {
        stop("Missing responses are incompatible with missing = 'all.obs'.")
      }
      keep[group_i] <- if(missing %in% c("complete.obs", "na.or.complete")) {
        observed == length(items_i)
      } else {
        observed > 0L
      }
      if(length(x_names[[i]])) {
        predictors <- x_names[[i]]
        if(!all(predictors %in% names(data))) {
          stop("Missing exogenous predictor column(s): ",
               paste(setdiff(predictors, names(data)), collapse = ", "))
        }
        x <- data[group_i, predictors, drop = FALSE]
        if(!all(vapply(x, is.numeric, logical(1L))) || any(is.infinite(as.matrix(x)))) {
          stop("Exogenous predictors must be numeric and finite; use numeric basis or dummy columns.")
        }
        incomplete <- !stats::complete.cases(x)
        missing_x <- missing_x + sum(incomplete & keep[group_i])
        keep[group_i] <- keep[group_i] & !incomplete
        if(conditional_ls && any(keep[group_i])) {
          design <- scale(as.matrix(x[keep[group_i], , drop = FALSE]), scale = FALSE)
          if(qr(design)$rank < ncol(design)) {
            stop("The conditional predictor design is rank deficient in group ", i, ".")
          }
        }
      }
      if(!any(keep[group_i])) stop("No observations remain in group ", i)

    }

    data <- data[keep, , drop = FALSE]
    if(missing_x > 0L) {
      warning("Excluded ", missing_x, " observation(s) with missing exogenous predictors.")
    }

    if(nrow(data) == 0L) {
      stop("No observations remain after removing cases with all model variables missing")
    }

    if(std.ov && cor == "pearson" && (conditional_x || missing %in% c("ml", "fiml"))) {
      data <- standardize_lcfa_raw_data(data = data,
                                        group = group,
                                        group_label = group_label,
                                        item_names = item_names,
                                        ngroups = ngroups)
    }

  }

  #### Sample statistics ####

  X <- vector("list", length = ngroups)
  nobs_list <- vector("list", length = ngroups)
  sample.mean_list <- vector("list", length = ngroups)
  sample.cov_input <- vector("list", length = ngroups)
  NVCOV <- vector("list", length = ngroups)
  VCOV_cov <- vector("list", length = ngroups)
  NVCOV_means <- vector("list", length = ngroups)
  VCOV_means <- vector("list", length = ngroups)
  WLS.V <- vector("list", length = ngroups)
  thresholds <- vector("list", length = ngroups)
  fit_cov <- vector("list", length = ngroups)
  fit_means <- vector("list", length = ngroups)
  fit_moments <- NULL
  fiml_moments <- FALSE
  direct_fiml <- FALSE
  direct_patterns <- vector("list", length = ngroups)
  x_patterns <- x_mean <- vector("list", ngroups)

  dwls_x <- NULL
  if(conditional_ls) {

    dwls_x <- vector("list", ngroups)
    joint_names <- Map(c, item_names, x_names)
    joint_cov <- joint_mean <- vector("list", ngroups)
    if(sample_stats_only) {
      nobs_list <- normalize_lcfa_sample_nobs(sample.nobs, ngroups, group_label)
      joint_mean <- normalize_lcfa_sample_mean(sample.mean, joint_names, ngroups,
                                              group_label, meanstructure, std.ov = FALSE)
      for(i in seq_len(ngroups)) {
        items <- item_names[[i]]
        predictors <- x_names[[i]]
        S <- validate_lcfa_sample_covariance(sample.cov[[i]], joint_names[[i]])
        sample.cov_input[[i]] <- S[items, items, drop = FALSE]
        if(std.ov) {
          if(any(diag(S)[items] <= 0)) stop("Observed variances must be positive to standardize responses.")
          scale <- rep(1, nrow(S))
          names(scale) <- rownames(S)
          scale[items] <- sqrt(diag(S)[items])
          S <- S/outer(scale, scale)
          joint_mean[[i]][items] <- 0
        }
        joint_cov[[i]] <- S
        NVCOV[[i]] <- .lcfa_normal_dwls_x(S, joint_mean[[i]], items, predictors)
        if(estimator == "dwls") WLS.V[[i]] <- diag(1/diag(NVCOV[[i]]))
      }
    } else {
      raw <- lapply(seq_len(ngroups), function(i) {
        extract_lcfa_group_data(data, group, group_label, joint_names, i, ngroups)
      })
      X <- Map(function(g, items) g[, items, drop = FALSE], raw, item_names)
      nobs_list <- lapply(X, nrow)
      if(cor == "pearson" && any(vapply(X, anyNA, logical(1L)))) {
        # A joint-moment scaffold retains the pairwise conditional estimates.
        for(i in seq_len(ngroups)) {
          Z <- as.matrix(raw[[i]][, x_names[[i]], drop = FALSE])
          z <- .lcfa_pairwise_dwls_x(X[[i]], Z, se_type, unit_weights = estimator == "uls")
          Sxx <- stats::cov(Z)
          Syx <- z$slopes %*% Sxx
          joint_cov[[i]] <- rbind(cbind(z$cov + tcrossprod(Syx, z$slopes), Syx),
                                  cbind(t(Syx), Sxx))
          xbar <- colMeans(Z)
          ybar <- as.numeric(z$means + z$slopes %*% xbar)
          joint_mean[[i]] <- setNames(c(ybar, xbar), joint_names[[i]])
          NVCOV[[i]] <- z$NACOV
          if(estimator == "dwls") WLS.V[[i]] <- diag(z$weights)
        }
      }
    }

  } else if(conditional_x) {

    joint_names <- Map(c, item_names, x_names)
    joint_cov <- joint_mean <- vector("list", ngroups)
    if(sample_stats_only) {
      nobs_list <- normalize_lcfa_sample_nobs(sample.nobs, ngroups, group_label)
      joint_mean <- normalize_lcfa_sample_mean(sample.mean, joint_names, ngroups,
                                              group_label, meanstructure, std.ov = FALSE)
    } else {
      sample.cov <- vector("list", ngroups)
    }
    for(i in seq_len(ngroups)) {
      raw <- NULL
      if(!sample_stats_only) {
        raw <- extract_lcfa_group_data(data, group, group_label, joint_names, i, ngroups)
        X[[i]] <- raw[, item_names[[i]], drop = FALSE]
        if(anyNA(X[[i]])) {
          if(!missing %in% c("ml", "fiml")) {
            stop("With incomplete outcomes and observed predictors, use missing = 'ml' ",
                 "for conditional FIML or 'complete.obs' for complete cases.")
          }
          direct_fiml <- TRUE
        }
      }
      moments <- .lcfa_x_moments(raw, item_names[[i]], x_names[[i]], sample.cov[[i]],
                                 joint_mean[[i]], nobs_list[[i]], meanstructure, std.ov)
      n <- moments$n
      nobs_list[[i]] <- n
      sample.cov[[i]] <- moments$cov
      sample.cov_input[[i]] <- moments$cov_input
      sample.mean_list[[i]] <- moments$means
      x_patterns[[i]] <- moments$x_patterns
      direct_patterns[[i]] <- moments$patterns
      x_mean[[i]] <- moments$mean_x
      if(sample_stats_only) {
        joint_cov[[i]] <- moments$joint_cov
        joint_mean[[i]] <- moments$joint_mean
      }
    }

  } else if(sample_stats_only) {

    nobs_list <- normalize_lcfa_sample_nobs(sample.nobs = sample.nobs,
                                            ngroups = ngroups,
                                            group_label = group_label)

    sample.mean_list <- normalize_lcfa_sample_mean(sample.mean = sample.mean,
                                                   item_names = item_names,
                                                   ngroups = ngroups,
                                                   group_label = group_label,
                                                   meanstructure = meanstructure,
                                                   std.ov = std.ov)

    for(i in seq_len(ngroups)) {

      S_input <- validate_lcfa_sample_covariance(sample.cov[[i]],
                                                 item_names = item_names[[i]])

      sample.cov_input[[i]] <- S_input

      S <- prepare_lcfa_sample_covariance(S = S_input,
                                          sample.nobs = nobs_list[[i]],
                                          std.ov = std.ov,
                                          likelihood = likelihood)

      sample.cov[[i]] <- S

      NVCOV[[i]] <- asymptotic_normal(S,
                                      cov = !std.ov,
                                      diag = FALSE)
      VCOV_cov[[i]] <- NVCOV[[i]]/nobs_list[[i]]
      WLS.V[[i]] <- diag(1/diag(NVCOV[[i]]))

      if(std.ov) {

        NVCOV_means[[i]] <- matrix(0,
                                    nrow = nrow(S_input),
                                    ncol = ncol(S_input),
                                    dimnames = dimnames(S_input))

      } else {

        NVCOV_means[[i]] <- S_input

      }

      VCOV_means[[i]] <- NVCOV_means[[i]]/nobs_list[[i]]
      thresholds[[i]] <- list()

    }

  } else {

    sample.cov <- normalize_lcfa_group_input(sample.cov, ngroups)

    #### Data per group ####

    for(i in seq_len(ngroups)) {

      X[[i]] <- extract_lcfa_group_data(data = data,
                                        group = group,
                                        group_label = group_label,
                                        item_names = item_names,
                                        i = i,
                                        ngroups = ngroups)

    }

    has_missing <- any(vapply(X, FUN = anyNA, FUN.VALUE = logical(1L)))
    direct_fiml <- missing == "ml" && has_missing
    fiml_moments <- missing == "fiml" && has_missing

    if(fiml_moments) {

      if(cor != "pearson") {
        stop("The saturated multivariate-normal moment estimator requires continuous variables")
      }

      if(se_type == "robust") {
        stop("Robust covariance estimation is not yet implemented for ",
             "incomplete multivariate-normal moments")
      }

      #### Saturated incomplete-data moments ####

      control_moments <- control.moments
      if(is.null(control_moments$rstarts)) control_moments$rstarts <- 1L
      if(is.null(control_moments$cores)) control_moments$cores <- 1L

      if(ngroups < 2L) {
        data_moments <- X[[1L]]
        group_moments <- NULL
        variables_moments <- item_names[[1L]]
      } else {
        data_moments <- data
        group_moments <- group
        variables_moments <- item_names
      }

      fit_moments <- lmvnorm(data = data_moments,
                             group = group_moments,
                             variables = variables_moments,
                             se = "information",
                             do.fit = TRUE,
                             message = message,
                             control = control_moments)

      moment_param <- fit_moments@modelInfo$data_param
      moment_VCOV <- .fit_uncertainty(fit_moments)$vcov

      for(i in seq_len(ngroups)) {

        M_name <- moment_param$means_group[i]
        S_name <- moment_param$S_group[i]

        M <- fit_moments@transformed_pars[[M_name]]
        S <- fit_moments@transformed_pars[[S_name]]

        mean_labels <- fit_moments@modelInfo$parameters_labels[
          fit_moments@modelInfo$parameters_labels %in%
            c(fit_moments@modelInfo$trans[[M_name]])
        ]
        S_labels <- fit_moments@modelInfo$parameters_labels[
          fit_moments@modelInfo$parameters_labels %in%
            c(fit_moments@modelInfo$trans[[S_name]])
        ]

        nobs_list[[i]] <- fit_moments@dataList$nobs_group[[i]]
        sample.mean_list[[i]] <- c(M)
        names(sample.mean_list[[i]]) <- rownames(M)
        sample.cov[[i]] <- S
        sample.cov_input[[i]] <- S

        VCOV_means[[i]] <- moment_VCOV[mean_labels, mean_labels,
                                       drop = FALSE]
        VCOV_cov[[i]] <- moment_VCOV[S_labels, S_labels,
                                     drop = FALSE]
        NVCOV_means[[i]] <- VCOV_means[[i]]*nobs_list[[i]]
        NVCOV[[i]] <- VCOV_cov[[i]]*nobs_list[[i]]
        WLS.V[[i]] <- diag(1/diag(NVCOV[[i]]))
        thresholds[[i]] <- list()

      }

    } else if(direct_fiml) {

      #### Direct pattern-likelihood FIML ####

      for(i in seq_len(ngroups)) {

        direct_patterns[[i]] <- create_lmvnorm_patterns(X[[i]])
        nobs_list[[i]] <- nrow(X[[i]])
        sample.mean_list[[i]] <- colMeans(X[[i]], na.rm = TRUE)

        S_pairwise <- initial_lmvnorm_covariance(X[[i]])
        S_pairwise <- S_pairwise*(nobs_list[[i]]-1L)/nobs_list[[i]]
        dimnames(S_pairwise) <- list(item_names[[i]], item_names[[i]])

        sample.cov[[i]] <- S_pairwise
        sample.cov_input[[i]] <- S_pairwise
        NVCOV[[i]] <- asymptotic_normal(S_pairwise,
                                        cov = TRUE,
                                        diag = FALSE)
        VCOV_cov[[i]] <- NVCOV[[i]]/nobs_list[[i]]
        NVCOV_means[[i]] <- S_pairwise
        VCOV_means[[i]] <- S_pairwise/nobs_list[[i]]
        WLS.V[[i]] <- diag(1/diag(NVCOV[[i]]))
        thresholds[[i]] <- list()

      }

    } else {

      #### Complete-data or ordinary sample statistics ####

      for(i in seq_len(ngroups)) {

        control_i <- control.moments

        if(ngroups < 2L) {
          control_i$subfix <- ""
        } else {
          control_i$subfix <- paste0(".", group_label[i])
        }

        missing_i <- if(missing %in% c("ml", "fiml")) {
          "pairwise.complete.obs"
        } else {
          missing
        }

        direct_complete_ml <- cor == "pearson" &&
          control$estimator %in% c("ml", "fml") &&
          !anyNA(X[[i]])

        source_se <- !direct_complete_ml
        control_i$propagate_uncertainty <- source_se

        sample_stats <- estimate_lcfa_sample_statistics(
          data = X[[i]],
          model = model,
          cor = cor,
          std.ov = std.ov,
          se = se_type,
          compute_se = source_se,
          likelihood = likelihood,
          missing = missing_i,
          control = control_i,
          ...
        )

        fit_means[[i]] <- sample_stats$fit_means
        fit_cov[[i]] <- sample_stats$fit_cov

        nobs_list[[i]] <- fit_cov[[i]]@dataList$nobs
        S_names <- names(fit_cov[[i]]@transformed_pars)
        S_names <- S_names[startsWith(S_names, "S")]

        if(length(S_names) != 1L) {
          stop("Exactly one sample covariance/correlation matrix was expected per group.")
        }

        sample.cov[[i]] <- fit_cov[[i]]@transformed_pars[[S_names]]
        sample.cov_input[[i]] <- sample.cov[[i]]

        if(source_se) {

          VCOV_cov[[i]] <- stored_sample_vcov_lcfa(fit_cov[[i]])
          NVCOV[[i]] <- VCOV_cov[[i]]*fit_cov[[i]]@dataList$nobs
          VCOV_means[[i]] <- stored_sample_vcov_lcfa(fit_means[[i]])
          NVCOV_means[[i]] <-
            VCOV_means[[i]]*fit_means[[i]]@dataList$nobs

        } else {

          NVCOV[[i]] <- asymptotic_normal(sample.cov[[i]],
                                          cov = !std.ov,
                                          diag = FALSE)
          VCOV_cov[[i]] <- NVCOV[[i]]/fit_cov[[i]]@dataList$nobs

          if(std.ov) {
            NVCOV_means[[i]] <- matrix(
              0, nrow = nrow(sample.cov[[i]]),
              ncol = ncol(sample.cov[[i]]),
              dimnames = dimnames(sample.cov[[i]])
            )
          } else {
            NVCOV_means[[i]] <- sample.cov[[i]]
          }

          VCOV_means[[i]] <-
            NVCOV_means[[i]]/fit_means[[i]]@dataList$nobs

        }

        WLS.V[[i]] <- diag(1/diag(NVCOV[[i]]))

        idx_taus <- startsWith(names(fit_cov[[i]]@transformed_pars),
                               "taus")
        thresholds[[i]] <- fit_cov[[i]]@transformed_pars[idx_taus]

        idx_means <- startsWith(names(fit_means[[i]]@transformed_pars),
                                "means")

        if(any(idx_means)) {

          M <- fit_means[[i]]@transformed_pars[[which(idx_means)[1L]]]
          sample.mean_list[[i]] <- c(M)
          names(sample.mean_list[[i]]) <- rownames(M)

        } else {

          sample.mean_list[[i]] <-
            setNames(rep(0, length(item_names[[i]])), item_names[[i]])

        }

      }

    }

  }

  #### Lavaan model structure ####

  sample.cov_lav <- if(sample_stats_only) sample.cov_input else sample.cov
  sample.th_lav <- NULL

  if(cor == "poly" && !conditional_ls) {

    sample.th_lav <- lapply(seq_len(ngroups), FUN = \(i) {
      lcfa_lavaan_sample_thresholds(
        threshold_blocks = thresholds[[i]],
        item_names = item_names[[i]]
      )
    })

    threshold_indices <- lapply(sample.th_lav, FUN = \(x) {
      attr(x, "th.idx")
    })

    if(ngroups == 1L) {

      sample.th_lav <- sample.th_lav[[1L]]

    } else {

      sample.th_lav <- lapply(sample.th_lav, FUN = \(x) {
        attr(x, "th.idx") <- NULL
        return(x)
      })
      names(sample.th_lav) <- group_label
      names(threshold_indices) <- group_label
      attr(sample.th_lav, "th.idx") <- threshold_indices

    }

  }

  if(ngroups > 1L && (sample_stats_only || fiml_moments || direct_fiml)) {
    names(sample.cov_lav) <- group_label
    names(sample.mean_list) <- group_label
    names(nobs_list) <- group_label
  }

  response_cor <- positive && (cor %in% c("poly", "yule") ||
    (std.ov && estimator == "dwls" && !conditional_ls && !direct_fiml && !fiml_moments))

  lavaan_model <- if(structural_model) lavaan::sem else lavaan::cfa

  lavaan_args <- list(model = model,
                      sample.cov = unwrap_lcfa_group_input(sample.cov_lav, ngroups),
                      sample.mean = if(meanstructure) {
                        unwrap_lcfa_group_input(sample.mean_list, ngroups)
                      } else {
                        NULL
                      },
                      sample.th = sample.th_lav,
                      sample.nobs = unwrap_lcfa_group_input(nobs_list, ngroups),
                      group = group,
                      NACOV = if(sample_stats_only) {
                        NULL
                      } else {
                        unwrap_lcfa_group_input(NVCOV, ngroups)
                      },
                      WLS.V = if(sample_stats_only) {
                        NULL
                      } else {
                        unwrap_lcfa_group_input(WLS.V, ngroups)
                      },
                      ordered = ordered,
                      std.lv = std.lv,
                      std.ov = std.ov,
                      meanstructure = meanstructure,
                      do.fit = FALSE,
                      warn = FALSE)
  if(conditional_x) {
    dots$fixed.x <- TRUE
    dots$conditional.x <- TRUE
    lavaan_args$NACOV <- lavaan_args$WLS.V <- NULL
    # Responses have already been standardized if requested; predictors retain their units.
    lavaan_args$std.ov <- FALSE
    joint_scaffold <- sample_stats_only || (conditional_ls && !is.null(joint_cov[[1L]]))
    if(joint_scaffold) {
      names(joint_cov) <- names(joint_mean) <- group_label
      lavaan_args$sample.cov <- unwrap_lcfa_group_input(joint_cov, ngroups)
      lavaan_args$sample.mean <- unwrap_lcfa_group_input(joint_mean, ngroups)
      lavaan_args$group <- NULL
      lavaan_args$sample.nobs <- unwrap_lcfa_group_input(nobs_list, ngroups)
      if(conditional_ls) {
        if(estimator == "dwls" && is.null(dots$WLS.V)) {
          if(!is.null(dots$NACOV)) {
            # Use the same sampling covariance for weighting and inference.
            supplied <- dots$NACOV
            if(!is.list(supplied)) supplied <- list(supplied)
            if(length(supplied) != ngroups) stop("Supply one NACOV matrix per group.")
            WLS.V <- lapply(supplied, function(V) {
              variances <- diag(as.matrix(V))
              if(any(!is.finite(variances) | variances <= 0)) {
                stop("The diagonal of NACOV must be finite and positive for DWLS.")
              }
              diag(1/variances)
            })
          }
          lavaan_args$WLS.V <- unwrap_lcfa_group_input(WLS.V, ngroups)
        }
        if(is.null(dots$NACOV)) lavaan_args$NACOV <- unwrap_lcfa_group_input(NVCOV, ngroups)
      }
    } else {
      lavaan_args$sample.cov <- lavaan_args$sample.mean <- lavaan_args$sample.nobs <- NULL
      lavaan_args$data <- data
      if(direct_fiml) dots$missing <- "ml"
      if(conditional_ls && has_thresholds && missing == "pairwise.complete.obs") {
        dots$missing <- "pairwise"
      }
    }
    if(conditional_ls) {
      dots$estimator <- toupper(estimator)
      # With do.fit = FALSE lavaan otherwise defaults to empirical weights
      # even for continuous normal-theory sampling covariances.
      dots$se <- if(cor == "pearson" && se_type == "standard") "robust.sem.nt" else "robust.sem"
      # Conditional least squares includes unrestricted response intercepts in the
      # first-stage moments, also when they are profiled out of the CFA.
      lavaan_args$meanstructure <- TRUE
      if(conditional_yule) {
        # Only the ordinal parameter table is needed from lavaan.
        lavaan_args$ordered <- TRUE
        if(ngroups > 1L) dots$group.label <- group_label
        dots$samplestats <- dots$h1 <- dots$baseline <- FALSE
        yule_NACOV <- normalize_lcfa_group_input(dots$NACOV, ngroups)
        yule_WLS.V <- normalize_lcfa_group_input(dots$WLS.V, ngroups)
        if(!is.list(yule_NACOV) || length(yule_NACOV) != ngroups ||
           !is.list(yule_WLS.V) || length(yule_WLS.V) != ngroups) {
          stop("Supply one NACOV or WLS.V matrix per group.")
        }
        dots$NACOV <- dots$WLS.V <- NULL
      }
    }
  }
  if(response_cor) {
    dots$parameterization <- "theta"
    if(!has_thresholds) {
      dots$correlation <- TRUE
      # The correlation scaffold has fixed response scales under ULS.
      dots$estimator <- "ULS"
      lavaan_args$ordered <- FALSE
      # Its ULS weights cover means and correlations together.
      lavaan_args$WLS.V <- NULL
      lavaan_args$NACOV <- NULL
    }
  }
  lavaan_args <- c(lavaan_args, dots)
  LAV <- withCallingHandlers(do.call(lavaan_model, lavaan_args), warning = function(w) {
    if(response_cor && !has_thresholds &&
       grepl("variances of observed variables are ignored in a correlation",
             conditionMessage(w), fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })

  tab <- LAV@ParTable
  if(response_cor && !has_thresholds &&
     any(tab$user == 1L & tab$op == "~~" & tab$lhs == tab$rhs &
         tab$lhs %in% unlist(item_names, use.names = FALSE))) {
    # Lavaan fixes all raw residual variances to one in a correlation model.
    # Restore any other explicitly fixed response scales from the syntax.
    specified <- lavaan::lavaanify(model, ngroups = ngroups)
    fixed <- which(specified$op == "~~" & specified$lhs == specified$rhs &
                   specified$user == 1L & specified$free == 0L &
                   !is.na(specified$ustart) & specified$ustart != 1)
    for(j in fixed) {
      i <- specified$group[j]
      if(!(specified$lhs[j] %in% item_names[[i]])) next
      row <- which(tab$group == i & tab$lhs == specified$lhs[j] &
                   tab$op == "~~" & tab$lhs == tab$rhs)
      tab$ustart[row] <- tab$start[row] <- tab$est[row] <- specified$ustart[j]
    }
    LAV@ParTable <- tab
  }

  LAV@Options$positive <- positive

  lavmodel <- LAV@Model
  item_label <- LAV@Data@ov.names
  nobs_list <- LAV@Data@nobs
  if(conditional_ls) {
    if(!conditional_yule) {
      observed <- lavaan::lavInspect(LAV, "wls.obs", drop.list.single.group = FALSE)
      weights <- lavaan::lavInspect(LAV, "wls.v", drop.list.single.group = FALSE)
      nacov <- lavaan::lavInspect(LAV, "gamma", drop.list.single.group = FALSE)
      h1 <- lavaan::lavInspect(LAV, "h1", drop.list.single.group = FALSE)
    }
    for(i in seq_len(ngroups)) {
      if(conditional_yule) {
        Z <- as.matrix(raw[[i]][, x_names[[i]], drop = FALSE])
        Y <- X[[i]][, item_label[[i]], drop = FALSE]
        z <- .lcfa_yule_x_moments(Y, Z)
        stat_names <- names(z$observed)
        if(!is.null(yule_NACOV[[i]])) {
          z$NACOV <- .lcfa_yule_x_matrix(yule_NACOV[[i]], stat_names, "NACOV")
        }
        w <- if(estimator == "uls") rep(1, length(stat_names)) else 1/diag(z$NACOV)
        if(!is.null(yule_WLS.V[[i]])) {
          w <- diag(.lcfa_yule_x_matrix(yule_WLS.V[[i]], stat_names, "WLS.V"))
        }
        x_mean[[i]] <- colMeans(Z)
      } else {
        moments <- h1[[i]]
        stat_names <- names(observed[[i]])
        w <- diag(weights[[i]])
        dimnames(nacov[[i]]) <- list(stat_names, stat_names)
        z <- list(observed = observed[[i]], NACOV = nacov[[i]],
                  cov = moments$res.cov, means = moments$res.int,
                  slopes = moments$res.slopes, thresholds = moments$res.th)
        x_mean[[i]] <- moments$mean.x
      }
      if(any(!is.finite(w) | w <= 0) || any(!is.finite(z$NACOV))) {
        stop("Invalid conditional least-squares weights or sampling covariances in group ", i, ".")
      }
      z$weights <- setNames(w, stat_names)
      dwls_x[[i]] <- z
      sample.cov[[i]] <- z$cov
      sample.mean_list[[i]] <- z$means
      if(!sample_stats_only) sample.cov_input[[i]] <- z$cov
      if(has_thresholds) {
        items <- item_label[[i]]
        th <- z$thresholds
        thresholds[[i]] <- lapply(items, function(item) {
          values <- th[sub("\\|.*", "", names(th)) == item]
          matrix(values, ncol = 1L, dimnames = list(names(values), item))
        })
        names(thresholds[[i]]) <- paste0("taus", items)
      }
    }
  }

  if(sample_stats_only && ngroups > 1L) {

    lav_group_label <- tryCatch(lavaan::lavInspect(LAV, "group.label"),
                                error = function(e) NULL)

    if(length(lav_group_label) == ngroups) {
      group_label <- lav_group_label
    }

  }

  model_out <- getmodel_fromlavaan(LAV)

  if(ngroups == 1L) {
    model_out <- list(model_out)
  }

  nitems <- as.list(lavmodel@nvar)
  nfactors <- lapply(model_out, FUN = \(x) ncol(x$lambda))
  factor_label <- lapply(seq_len(ngroups), FUN = \(i) lavaan::lavNames(LAV, "lv", group = i))

  #### Normalize mean and threshold structures ####

  correlation_only <- response_cor && !has_thresholds && estimator == "dwls"
  if(correlation_only) {
    measured_labels <- unlist(lapply(model_out, function(x) {
      unlist(x[c("lambda", "beta", "psi", "theta")], use.names = FALSE)
    }), use.names = FALSE)
  }

  for(i in seq_len(ngroups)) {

    p <- nitems[[i]]
    q <- nfactors[[i]]
    items <- item_label[[i]]
    factors <- factor_label[[i]]

    if(is.null(model_out[[i]]$nu) || length(model_out[[i]]$nu) == 0L) {
      model_out[[i]]$nu <- matrix(0, nrow = p, ncol = 1L,
                                  dimnames = list(items, "intrcp"))
    }

    if(is.null(model_out[[i]]$alpha) || length(model_out[[i]]$alpha) == 0L) {
      model_out[[i]]$alpha <- matrix(0, nrow = q, ncol = 1L,
                                     dimnames = list(factors, "intrcp"))
    }

    missing_beta <- is.null(model_out[[i]]$beta) ||
      length(model_out[[i]]$beta) == 0L

    if(structural_model && missing_beta && !conditional_x) {
      stop("lavaan did not provide the LISREL beta matrix required for the ",
           "latent structural regressions.")
    }

    if(missing_beta) {

      model_out[[i]]$beta <- matrix(
        0, nrow = q, ncol = q,
        dimnames = list(factors, factors)
      )

    } else {

      beta <- as.matrix(model_out[[i]]$beta)

      if(!identical(dim(beta), c(q, q))) {
        stop("The lavaan structural regression matrix has incompatible dimensions.")
      }

      if(is.null(rownames(beta)) || is.null(colnames(beta))) {
        dimnames(beta) <- list(factors, factors)
      } else {
        if(!setequal(rownames(beta), factors) ||
           !setequal(colnames(beta), factors)) {
          stop("The lavaan structural regression matrix does not match the latent factors.")
        }
        beta <- beta[factors, factors, drop = FALSE]
      }

      model_out[[i]]$beta <- beta

    }

    if(length(x_names[[i]])) {
      gamma <- model_out[[i]]$gamma
      predictors <- LAV@Data@ov.names.x[[i]]
      if(!is.matrix(gamma) || !setequal(predictors, x_names[[i]]) ||
         !identical(dim(gamma), c(q, length(predictors)))) {
        stop("The lavaan Gamma matrix does not match the model factors and predictors.")
      }
      dimnames(gamma) <- list(factors, predictors)
      model_out[[i]]$gamma <- gamma[, x_names[[i]], drop = FALSE]
    }

    if(has_thresholds) {

      if(is.null(model_out[[i]]$tau) || length(model_out[[i]]$tau) == 0L) {
        stop("The ordinal CFA model did not produce threshold parameters.")
      }

      tau_names <- if(conditional_ls) {
        names(dwls_x[[i]]$thresholds)
      } else if(ngroups == 1L) {
        names(sample.th_lav)
      } else {
        names(sample.th_lav[[i]])
      }

      if(is.null(dim(model_out[[i]]$tau))) {
        model_out[[i]]$tau <- matrix(model_out[[i]]$tau, ncol = 1L)
      }

      if(length(tau_names) != nrow(model_out[[i]]$tau)) {
        stop("The lavaan threshold matrix and sample thresholds have different lengths.")
      }

      rownames(model_out[[i]]$tau) <- tau_names

      if(is.null(colnames(model_out[[i]]$tau))) {
        colnames(model_out[[i]]$tau) <- "threshold"
      }

    }

    if(response_cor && !has_thresholds) {
      # Identify the response scales when only correlations are modeled.
      variances <- diag(model_out[[i]]$theta)
      free <- is.na(suppressWarnings(as.numeric(variances)))
      variances[free] <- 1
      diag(model_out[[i]]$theta) <- variances
    }

    if(correlation_only) {
      # Standardized sample means have zero sampling variance and DWLS
      # gives them zero weight. Keep coefficients shared with measured terms.
      for(nm in c("nu", "alpha")) {
        intercepts <- model_out[[i]][[nm]]
        free <- is.na(suppressWarnings(as.numeric(intercepts)))
        intercepts[free & !(intercepts %in% measured_labels)] <- 0
        model_out[[i]][[nm]] <- intercepts
      }
    }

  }

  #### Number of modeled sample statistics ####

  if(has_thresholds) {

    npatterns <- lapply(seq_len(ngroups), FUN = \(i) {
      p <- nitems[[i]]
      p*(p-1L)/2L+length(model_out[[i]]$tau)
    })

  } else if(response_cor) {

    estimated_means <- meanstructure && estimator != "dwls"
    npatterns <- lapply(nitems, FUN = \(p) p*(p-1L)/2L+estimated_means*p)

  } else if(meanstructure) {

    npatterns <- lapply(nitems, FUN = \(p) 0.5*p*(p+1)+p)

  } else {

    npatterns <- lapply(nitems, FUN = \(p) 0.5*p*(p+1))

  }
  if(conditional_x) {
    npatterns <- Map(function(n, p, x) n+p*length(x), npatterns, nitems, x_names)
  }

  if(is.null(args)) {
    args <- as.list(match.call(expand.dots = TRUE))[-1L]
  }

  #### Store objects in dataList ####

  dataList <- list(ngroups = ngroups,
                   data = data,
                   data_per_group = X,
                   sample_stats_only = sample_stats_only,
                   nobs = nobs_list,
                   sample.nobs = nobs_list,
                   nitems = nitems,
                   npatterns = npatterns,
                   nfactors = nfactors,
                   positive = positive,
                   response_cor = response_cor,
                   correlation_only = correlation_only,
                   estimator = estimator,
                   likelihood = likelihood,
                   cor = cor,
                   se_type = se_type,
                   control.moments = control.moments,
                   meanstructure = meanstructure,
                   structural_model = structural_model,
                   conditional_x = conditional_x,
                   dwls_x = dwls_x,
                   x_names = x_names,
                   x_mean = x_mean,
                   x_patterns = x_patterns,
                   missing = missing,
                   group = group,
                   group_label = group_label,
                   item_label = item_label,
                   factor_label = factor_label,
                   LAV = LAV,
                   args = args,
                   model = model_out,
                   sample.cov = sample.cov,
                   sample.cov.input = sample.cov_input,
                   sample.mean = sample.mean_list,
                   NVCOV = NVCOV,
                   VCOV = VCOV_cov,
                   NVCOV_means = NVCOV_means,
                   VCOV_means = VCOV_means,
                   WLS.V = WLS.V,
                   thresholds = thresholds,
                   fit_means = fit_means,
                   fit_cov = fit_cov,
                   fit_moments = fit_moments,
                   fiml_moments = fiml_moments,
                   direct_fiml = direct_fiml,
                   direct_patterns = direct_patterns)

  #### Result ####

  return(dataList)

}
