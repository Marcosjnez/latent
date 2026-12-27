# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) any_gaussian <- gaussian_names <- init_mean <- NULL

#### Objects for items with a given conditional likelihood ####

objects_gaussian_lca <- function(data, patterns, gaussian, nclasses) {

  ngaussian <- length(gaussian) # Number of gaussian items
  any_gaussian <- ifelse(ngaussian > 0L, TRUE, FALSE)
  gaussian_names <- gaussian
  gaussian <- list(any_gaussian = any_gaussian,
                   ngaussian = ngaussian,
                   gaussian_names = gaussian_names)

  if(any_gaussian) {

    init_mean <- init_var <- init_logvar <- list()

    j <- 1L
    for(name in gaussian_names) {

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

    gaussian$init_mean <- init_mean
    gaussian$init_var <- init_var
    gaussian$init_logvar <- init_logvar
    gaussian$patterns_gaussian <- as.matrix(
      data[patterns$full2short, gaussian_names, drop = FALSE])

  }

  return(gaussian)

}

#### Functions for conditional likelihood model structures ####

model_gaussian_lca <- function(nclasses, dataList) {

  list2env(dataList$gaussian, envir = environment())

  class_names <- dataList$class_names
  list_struct <- list()
  k <- 1L

  # Model for gaussian items:
  if(any_gaussian) {

    for(name in gaussian_names) {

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

  }

  return(list_struct)

}

#### Functions for conditional likelihood model constraints ####

constraints_gaussian_lca <- function(dataList, param, trans) {

  list2env(dataList$gaussian, envir = environment())

  if(any_gaussian) {

    # Fix the standard deviations just to avoid that they are taken
    # as parameters and not as fixed parameters:
    param[gaussian_names] <- lapply(trans[gaussian_names],
                                    FUN = \(x) {
                                      x[c("stdv", "var"), ] <- "1";
                                      return(x)
                                    })

  }

  return(param)

}

#### Functions for starting values of conditional likelihood model parameters ####

start_gaussian_lca <- function(param, dataList, rstarts) {

  list2env(dataList$gaussian, envir = environment())

  nobs <- dataList$nobs
  nclasses <- dataList$nclasses
  init_param <- vector("list", length = rstarts)

  for(i in 1:rstarts) {

    init_param[[i]] <- list()
    j <- 1L

    if(any_gaussian) {

      for(name in gaussian_names) {

        rmean <- init_mean[[j]] + rnorm(nclasses,
                                        mean = 0,
                                        sd = sqrt(init_var[[j]]/nobs))
        init_param[[i]][[name]] <- rbind(rmean,
                                         sqrt(init_var[[j]]),
                                         init_var[[j]],
                                         init_logvar[[j]])
        dimnames(init_param[[i]][[name]]) <-
          dimnames(param[[name]])
        j <- j+1L

      }

    }

  }

  return(init_param)

}

#### Functions for conditional likelihood transformations ####

transformations_gaussian_lca <- function(trans, dataList) {

  list2env(dataList$gaussian, envir = environment())

  nclasses <- dataList$nclasses
  npatterns <- dataList$npatterns
  transforms <- list()
  k <- 1L

  # Conditional item likelihoods (gaussian):
  if(any_gaussian) {

    means <- c(do.call(rbind, lapply(trans[gaussian_names],
                                     FUN = \(x) x["mean", ])))
    stdv <- c(do.call(rbind, lapply(trans[gaussian_names],
                                    FUN = \(x) x["stdv", ])))
    vars <- c(do.call(rbind, lapply(trans[gaussian_names],
                                    FUN = \(x) x["var", ])))
    log_vars <- c(do.call(rbind, lapply(trans[gaussian_names],
                                        FUN = \(x) x["log(var)", ])))

    transforms[[k]] <- list(transform = "exponential",
                            parameters_in = list(log_vars),
                            parameters_out = list(vars))
    k <- k+1L

    # transforms[[k]] <- list(transform = "normal",
    #                         parameters_in = list(means, stdv),
    #                         parameters_out = list(trans$loglik[, gauss, ]),
    #                         extra = list(y = y, S = npatterns, J = Jgauss,
    #                                      I = nclasses))

    transforms[[k]] <- list(transform = "normal",
                            parameters_in = list(means, vars, trans$loglik),
                            parameters_out = list(trans$loglik),
                            extra = list(y = patterns_gaussian, S = npatterns,
                                         J = ngaussian, I = nclasses))
    k <- k+1L

    transforms[[k]] <- list(transform = "sqrt_vector",
                            parameters_in = list(vars),
                            parameters_out = list(stdv),
                            extra = list())
    k <- k+1L

  }

  return(transforms)

}
