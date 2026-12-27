# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) any_mvgaussian <- mvgaussian_names <- init_mean <- init_sigma <- NULL

#### Objects for items with a given conditional likelihood ####

objects_mvgaussian_lca <- function(data, patterns, mvgaussian, nclasses, target) {

  nmvgaussian <- length(mvgaussian) # Number of mvgaussian items
  any_mvgaussian <- ifelse(nmvgaussian > 0L, TRUE, FALSE)
  mvgaussian_names <- mvgaussian
  mvgaussian <- list(any_mvgaussian = any_mvgaussian,
                     nmvgaussian = nmvgaussian,
                     mvgaussian_names = mvgaussian_names,
                     target = target)

  if(any_mvgaussian) {

    init_mean <- init_var <- init_logvar <- init_sigma <- list()
    sigma_names <- paste("Sigma|Class", 1:nclasses, sep = "")
    j <- 1L
    for(name in mvgaussian_names) {

      init_mean[[j]] <- rep(mean(data[, name], na.rm = TRUE), times = nclasses)
      v <- stats::var(data[, name], na.rm = TRUE)
      if(!is.finite(v) || v <= 0) {
        stop("Gaussian variable '", name,
             "' has zero, undefined, or non-finite variance.")
      }
      init_var[[j]] <- rep(v, times = nclasses)
      init_logvar[[j]] <- log(init_var[[j]])
      j <- j+1L

    }

    sigma <- cov(data[, mvgaussian_names, drop = FALSE], use = "pairwise.complete.obs")
    # Start pairs without joint observations at zero covariance.
    sigma[is.na(sigma)] <- 0
    init_sigma <- rep(list(sigma), nclasses)

    mvgaussian$sigma_names <- sigma_names
    mvgaussian$init_mean <- init_mean
    mvgaussian$init_logvar <- init_logvar
    mvgaussian$init_var <- init_var
    mvgaussian$init_sigma <- init_sigma
    mvgaussian$patterns_mvgaussian <- as.matrix(
      data[patterns$full2short, mvgaussian_names, drop = FALSE])

  }

  return(mvgaussian)

}

#### Functions for conditional likelihood model structures ####

model_mvgaussian_lca <- function(nclasses, dataList) {

  list2env(dataList$mvgaussian, envir = environment())

  class_names <- dataList$class_names
  list_struct <- list()
  k <- 1L

  # Model for multivariate normal items:
  if(any_mvgaussian) {

    for(name in mvgaussian_names) {

      list_struct[[k]] <- list(name = name,
                               type = "matrix",
                               dim = c(4L, nclasses),
                               rownames = c("mean",
                                            "stdv",
                                            "var",
                                            "log(var)"),
                               colnames = class_names)
      k <- k+1L

    }

    # Sigma:
    for(j in seq_len(nclasses)) {

      # Set the name of the conditional covariances:
      sigma_labels <- matrix(
        paste0(
          rep(mvgaussian_names, times = nmvgaussian),
          "~~",
          rep(mvgaussian_names, each = nmvgaussian),
          "|Class",
          j
        ),
        nrow = nmvgaussian,
        ncol = nmvgaussian,
        dimnames = list(mvgaussian_names, mvgaussian_names)
      )
      # Fix the labels of the univariate gaussian model (variances)
      diag(sigma_labels) <- paste(mvgaussian_names,
                                  "[3,",
                                  j, "]",
                                  sep = "")

      list_struct[[k]] <- list(name = sigma_names[j],
                               type = "matrix",
                               dim = c(nmvgaussian, nmvgaussian),
                               rownames = mvgaussian_names,
                               colnames = mvgaussian_names,
                               symmetric = TRUE,
                               labels = sigma_labels)
      k <- k+1L

    }

  }

  return(list_struct)

}

#### Functions for conditional likelihood model constraints ####

constraints_mvgaussian_lca <- function(dataList, param, trans) {

  list2env(dataList$mvgaussian, envir = environment())

  if(any_mvgaussian) {

    # param[mvgaussian_names] <- trans[mvgaussian_names]
    param[mvgaussian_names] <- lapply(trans[mvgaussian_names],
                                      FUN = \(x) {
                                        x[c("stdv", "var"), ] <- "1";
                                        return(x)
                                      })

    ordering <- rownames(trans[[sigma_names[1]]])
    target <- target[ordering, ordering]
    nclasses <- dataList$nclasses
    for(j in 1:nclasses) {
      param[[sigma_names[j]]] <- diag(nmvgaussian)
      param[[sigma_names[j]]][target] <- trans[[sigma_names[j]]][target]
      # diag(param[[sigma_names[j]]]) <- diag(trans[[sigma_names[j]]])
      dimnames(param[[sigma_names[j]]]) <- dimnames(trans[[sigma_names[j]]])
    }

  }

  return(param)

}

#### Functions for starting values of conditional likelihood model parameters ####

start_mvgaussian_lca <- function(param, dataList, rstarts) {

  list2env(dataList$mvgaussian, envir = environment())

  nobs <- dataList$nobs
  nclasses <- dataList$nclasses
  init_param <- vector("list", length = rstarts)

  for(i in 1:rstarts) {

    init_param[[i]] <- list()
    j <- 1L

    # Initial values for multivariate gaussian items:
    if(any_mvgaussian) {

      for(name in mvgaussian_names) {

        rmean <- init_mean[[j]] + rnorm(nclasses,
                                        mean = 0,
                                        sd = sqrt(init_var[[j]]/sqrt(nobs)))
        init_param[[i]][[name]] <- rbind(rmean,
                                         sqrt(init_var[[j]]),
                                         init_var[[j]],
                                         init_logvar[[j]])
        dimnames(init_param[[i]][[name]]) <-
          dimnames(param[[name]])
        j <- j+1L

      }

      for(j in 1:nclasses) {

        init_param[[i]][[sigma_names[j]]] <- init_sigma[[j]]
        dimnames(init_param[[i]][[sigma_names[j]]]) <- dimnames(param[[sigma_names[j]]])

      }

    }

  }

  return(init_param)

}

#### Functions for conditional likelihood transformations ####

transformations_mvgaussian_lca <- function(trans, dataList) {

  list2env(dataList$mvgaussian, envir = environment())

  npatterns <- dataList$npatterns
  nclasses <- dataList$nclasses
  transforms <- list()
  k <- 1L

  # Conditional item likelihoods (multivariate gaussian):
  if(any_mvgaussian) {

    means <- c(do.call(rbind, lapply(trans[mvgaussian_names],
                                     FUN = \(x) x["mean", ])))
    stdv <- c(do.call(rbind, lapply(trans[mvgaussian_names],
                                    FUN = \(x) x["stdv", ])))
    vars <- c(do.call(rbind, lapply(trans[mvgaussian_names],
                                    FUN = \(x) x["var", ])))
    log_vars <- c(do.call(rbind, lapply(trans[mvgaussian_names],
                                        FUN = \(x) x["log(var)", ])))

    transforms[[k]] <- list(transform = "exponential",
                            parameters_in = list(log_vars),
                            parameters_out = list(vars))
    k <- k+1L

    transforms[[k]] <- list(transform = "sqrt_vector",
                            parameters_in = list(vars),
                            parameters_out = list(stdv),
                            extra = list())
    k <- k+1L

    transforms[[k]] <- list(transform = "mvnormal",
                            parameters_in = list(unlist(means),
                                                 unlist(trans[sigma_names]),
                                                 trans$loglik),
                            parameters_out = list(trans$loglik),
                            extra = list(y = patterns_mvgaussian, S = npatterns,
                                         J = nmvgaussian, I = nclasses))
    # k <- k+1L

  }

  return(transforms)

}
