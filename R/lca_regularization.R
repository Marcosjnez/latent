# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) {
  multinomial_names <- pi_hat_list <- patterns_gaussian <- patterns_mvgaussian <- NULL
}

#### Functions for regularization ####

bayes1 <- function(trans, nclasses, alpha, nobs, cov_patterns) {

  estimators <- list()

  if(alpha != 0) {

    # Get the indices corresponding to the unique covariate patterns:
    dt_uniq_X <- data.table::as.data.table(cov_patterns)
    counts_X <- dt_uniq_X[, .(index = .I[1], count = .N), by = names(dt_uniq_X)]
    uniques <- counts_X$index
    U <- length(uniques)
    G <- 1L

    for(i in uniques) {

      estimators[[G]] <- list(estimator = "bayesconst1",
                              parameters = list(trans$class[i, ]),
                              extra = list(K = nclasses,
                                           alpha = alpha,
                                           U = U,
                                           N = nobs,
                                           double_names = paste("P(Class|pattern",
                                                                i, ")", sep = "")))
      G <- G+1L

    }

  }

  return(estimators)

}

bayes2 <- function(trans, multinomial, nclasses, alpha, nobs) {

  estimators <- list()

  if(multinomial$any_multinomial & alpha != 0) {

    list2env(multinomial, envir = environment())

    G <- j <- 1L
    for(name in multinomial_names) {
      for(i in seq_len(nclasses)) {

        pihat <- pi_hat_list[[j]][, i]
        probs_by_class <- trans[[name]][multinomial_prob_rows[[j]], i]

        estimators[[G]] <- list(estimator = "bayesconst2",
                                parameters = list(probs_by_class),
                                extra = list(K = nclasses,
                                             pihat = pihat,
                                             alpha = alpha,
                                             N = nobs,
                                             double_names = paste("P(",
                                                                  name,
                                                                  "|Class", i, ")",
                                                                  sep = "")))
        G <- G+1L

      }
      j <- j+1L
    }

  }

  return(estimators)

}

bayes3 <- function(trans, gaussian, alpha, nclasses, nobs) {

  estimators <- list()

  if(gaussian$any_gaussian & alpha != 0) {

    list2env(gaussian, envir = environment())
    Y <- patterns_gaussian[, gaussian_names, drop = FALSE]
    varshat <- apply(Y, MARGIN = 2, FUN = var, na.rm = TRUE)*(nobs-1)/nobs
    G <- 1L

    for(i in 1:nclasses) {

      vars_by_class <- unlist(lapply(trans[gaussian_names],
                                     FUN = \(x) x["var", i]))
      estimators[[G]] <- list(estimator = "bayesconst3",
                              parameters = list(vars_by_class),
                              extra = list(K = nclasses,
                                           varshat = varshat,
                                           alpha = alpha,
                                           N = nobs,
                                           double_names = paste("vars|Class",
                                                                i, sep = "")))
      G <- G+1L

    }

  }

  return(estimators)

}

bayes4 <- function(trans, mvgaussian, alpha, nclasses, nobs) {

  estimators <- list()

  if(mvgaussian$any_mvgaussian & alpha != 0) {

    list2env(mvgaussian, envir = environment())
    Y <- patterns_mvgaussian[, mvgaussian_names, drop = FALSE]
    D <- diag(apply(Y, MARGIN = 2, FUN = var, na.rm = TRUE)*(nobs-1)/nobs)
    G <- 1L

    for(i in 1:nclasses) {

      estimators[[G]] <- list(estimator = "bayesconst4",
                              parameters = list(trans[[sigma_names[i]]]),
                              extra = list(K = nclasses,
                                           alpha = alpha,
                                           D = D,
                                           J = nmvgaussian,
                                           double_names = paste("Sigma|Class",
                                                                i, sep = "")))
      G <- G+1L

    }

  }

  return(estimators)

}

ridge <- function(trans, lambda, power, nobs) {

  estimators <- list()

  if(nrow(trans$beta) > 1L && !is.null(lambda) && !is.null(power)) {

    if(lambda != 0 && power != 0) {

      estimators[[1]] <- list(estimator = "ridge",
                              parameters = list(trans$beta[-1, ]),
                              extra = list(lambda = lambda,
                                           power = power,
                                           N = nobs,
                                           double_names = paste("Ridge(", power,
                                                                ")_coeffs",
                                                                sep = "")))

    }
  }

  return(estimators)

}

gaussloglik <- function(trans, alpha, nobs, cov_patterns) {

  estimators <- list()

  if(nrow(trans$beta) > 1L && alpha != 0) {

    p <- nrow(trans$beta)-1L
    q <- ncol(trans$beta)
    means <- matrix(0, nrow = p, ncol = q)
    sds <- apply(cov_patterns[, -1, drop = FALSE], MARGIN = 2, sd, na.rm = TRUE)
    sds <- matrix(sds, nrow = p, ncol = q) / alpha

    estimators[[1]] <- list(estimator = "gaussian_loglik",
                            parameters = list(trans$beta[-1, ]),
                            extra = list(means = means,
                                         sds = sds,
                                         alpha = alpha,
                                         N = nobs,
                                         double_names = "Gaussian_coeffs"))

  }

  return(estimators)

}
