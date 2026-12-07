# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 22/08/2026

create_estimators <- function(estimators, structures) {

  #### Check inputs ####

  if(!is.list(estimators)) {
    stop("estimators should be a list")
  }

  vector_structures <- unname(unique(c(unlist(structures))))
  nestimators <- length(estimators)

  estimator_names <- lapply(estimators,
                            FUN = \(x) x$estimator)
  inputs <- lapply(estimators,
                   FUN = \(x) x$parameters)
  indices <- .parameter_indices(inputs, structures, vector_structures)
  dots <- lapply(estimators,
                 FUN = \(x) x$extra)

  metadata_names <- c("group_index", "group_label",
                      "pattern_index", "role",
                      "covariance_name", "means_name", "moment_index")

  experimental_estimators <- c(
    "beta_loglik",
    "binomial_loglik",
    "exponential_loglik",
    "gamma_loglik",
    "laplace_loglik",
    "t_loglik",
    "weibull_loglik"
  )

  #### Create estimator control objects ####

  result <- vector("list", length = nestimators)

  for(i in seq_len(nestimators)) {

    estimator <- estimator_names[[i]]

    if(estimator %in% experimental_estimators) {
      stop("Estimator '", estimator, "' is present only as experimental ",
           "source code and is not registered because its derivative ",
           "interface is incomplete.")
    }

    est_objects <- switch(
      estimator,
      gaussian_loglik    = c("alpha", "means", "N", "sds"),
      poisson_loglik     = c("X"),
      cf                 = c("p", "q", "k"),
      geomin             = c("p", "q", "epsilon"),
      lclf               = c("p", "q", "epsilon"),
      oblimin            = c("p", "q", "gamma"),
      target             = c("target", "weight"),
      varimax            = c("p", "q"),
      varimin            = c("p", "q"),
      xtarget            = c("target", "weight", "w",
                             "psitarget", "psiweight"),
      ridge              = c("lambda", "power", "N"),
      lreg               = c("y", "X"),
      polycor            = c("p", "n", "N"),
      lca                = c("S", "I", "weights"),
      lhmm =, lhmmEM = c("S", "I", "lengths", "weights",
                         intersect("transition_index", names(dots[[i]]))),
      lcaEM              = c("S", "I", "weights"),
      bayesconst1        = c("K", "alpha", "N", "U"),
      bayesconst2        = c("K", "alpha", "N", "pihat"),
      bayesconst3        = c("K", "alpha", "N", "varshat"),
      bayesconst4        = c("K", "alpha", "J", "D"),
      logdetmat          = c("lower_indices", "logdetw", "p"),
      logdetR            = c("lower_indices", "logdetw", "p"),
      cfa_dwls           = c("q", "w", "p", "W", "w_means"),
      cfa_dwls_poly      = if(is.null(dots[[i]]$weights)) {
        c("q", "w", "p", "W", "w_thresholds")
      } else {
        c("w", "weights", "off_diagonal", "threshold_index", "slope_index")
      },
      cfa_dwls_x         = c("w", "weights", "off_diagonal"),
      cfa_ml             = c("p", "w", "n"),
      cfa_fml            = c("p", "w", "n"),
      cfa_fml_x          = c("p", "w", "n", "mean_x", "Sxx", "Syx"),
      stop("Unknown estimator: ", estimator)
    )

    extra_i <- dots[[i]]

    if(is.null(extra_i)) {
      extra_i <- list()
    }

    extra <- extra_i[c(est_objects,
                       "double_names",
                       "matrix_names")]

    if(length(est_objects) > 0L) {

      missing_objects <- setdiff(est_objects, names(extra))

      if(length(missing_objects) > 0L) {
        stop("Missing required object(s) for estimator '",
             estimator, "': ",
             paste(missing_objects, collapse = ", "))
      }

    }

    metadata <- extra_i[
      intersect(metadata_names, names(extra_i))
    ]

    result[[i]] <- c(
      list(estimator = estimator,
           indices = indices[[i]]),
      extra,
      metadata
    )

  }

  #### Result ####

  return(result)

}
