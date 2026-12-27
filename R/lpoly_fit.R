# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 06/09/2026

#### Auxiliary functions for fitting and post-estimation ####

fit_lpoly <- function(dataList, modelInfo, method) {

  if(method == "one-step") {

    control_optimizer <- modelInfo$control_optimizer
    control_optimizer$cores <- min(control_optimizer$rstarts,
                                   control_optimizer$cores)

    Optim <- optimizer(control_manifold = modelInfo$control_manifold,
                       control_transform = modelInfo$control_transform,
                       control_estimator = modelInfo$control_estimator,
                       control_optimizer = control_optimizer)

  } else {

    # The two-step estimates were already computed by create_lpoly_dataList().
    # Reuse them instead of running polyfast() a second time.
    Optim <- dataList$polychorics

    rownames(Optim$correlation) <- colnames(Optim$correlation) <-
      dataList$item_label
    names(Optim$thresholds) <- dataList$item_label

    threslds <- lapply(Optim$thresholds, FUN = function(x) {
      matrix(x[!is.infinite(x)], ncol = 1L)
    })

    Optim$parameters <- c(unlist(threslds, use.names = FALSE),
                          Optim$correlation[lower.tri(Optim$correlation,
                                                      diag = FALSE)])

    Optim$transparameters <- c(unlist(threslds, use.names = FALSE),
                               Optim$correlation[lower.tri(Optim$correlation,
                                                           diag = TRUE)])

    Optim$f <- 0

  }

  names(Optim$parameters) <- modelInfo$parameters_labels
  names(Optim$transparameters) <- modelInfo$transparameters_labels

  if(!is.null(Optim$g) && length(Optim$g) == length(modelInfo$parameters_labels)) {
    names(Optim$g) <- modelInfo$parameters_labels
  }

  if(!is.null(Optim$rg) && length(Optim$rg) == length(modelInfo$parameters_labels)) {
    names(Optim$rg) <- modelInfo$parameters_labels
  }

  if(!is.null(Optim$dir) && length(Optim$dir) == length(modelInfo$parameters_labels)) {
    names(Optim$dir) <- modelInfo$parameters_labels
  }

  #### Result ####

  return(Optim)

}

compute_se_lpoly <- function(dataList, modelInfo, Optim, parameters) {

  if(identical(modelInfo$control_optimizer$method, "two-step")) {
    return(compute_se_lpoly_two_step(dataList, modelInfo, parameters))
  }
  return(compute_se_lpoly_one_step(dataList, modelInfo, Optim, parameters))

}

compute_se_lpoly_one_step <- function(dataList, modelInfo, Optim, parameters) {

  data_param <- create_lpoly_data_param(dataList, modelInfo$control_optimizer)
  list2env(data_param, envir = environment())
  fit <- new("latent", call = match.call(), dataList = dataList,
             modelInfo = modelInfo, Optim = Optim)
  labels <- modelInfo$parameters_labels

  #### Composite-likelihood sandwich covariance ####

  H <- hessian(fit)
  scores <- composite_poly_scores(data = as.matrix(dataList$data),
                                  correlation = parameters[[S_matrix]],
                                  thresholds = parameters[taus_item])

  # Map each threshold and pair score to the free coordinates. Repeated
  # labels contribute to the same coordinate under equality constraints.
  S <- modelInfo$trans[[S_matrix]]
  natural <- c(unlist(modelInfo$trans[taus_item], use.names = FALSE),
               S[lower.tri(S)])
  D <- as.matrix(jacobian(fit)[natural, labels, drop = FALSE])
  scores <- scores %*% D
  if(isTRUE(modelInfo$control_optimizer$positive)) {
    fit@modelInfo$control_optimizer$se_method <- "KKT"
  }
  Hinv <- invert_hessian_latent(fit, H, labels)
  B <- crossprod(scores)/dataList$nobs^2
  VCOV <- tcrossprod(Hinv %*% B, Hinv)

  return(list(H = H, B = B, VCOV = VCOV, se = sqrt(diag(VCOV))))

}

compute_se_lpoly_two_step <- function(dataList, modelInfo, parameters) {

  data_param <- create_lpoly_data_param(dataList = dataList,
                                        control = modelInfo$control_optimizer)
  list2env(data_param, envir = environment())

  if(dataList$nitems == 1L) {
    # Thresholds are normal quantiles of the observed cumulative proportions.
    tau <- c(parameters[[taus_item]])
    p <- stats::pnorm(tau)
    n <- sum(!is.na(dataList$data[[1L]]))
    V <- (outer(p, p, pmin) - outer(p, p))/(n*outer(stats::dnorm(tau), stats::dnorm(tau)))
    dimnames(V) <- list(modelInfo$parameters_labels, modelInfo$parameters_labels)
    return(list(VCOV = V, se = sqrt(diag(V))))
  }

  ACOV <- asymptotic_poly(
    data = as.matrix(dataList$data),
    correlation = parameters[[S_matrix]],
    thresholds = parameters[taus_item],
    return_scores = FALSE,
    probability_floor = 1e-12,
    inversion_tolerance = 1e-10,
    polyfast_object = dataList$polychorics
  )

  rownames(ACOV$VCOV) <- colnames(ACOV$VCOV) <-
    modelInfo$parameters_labels
  se <- sqrt(diag(ACOV$VCOV))
  names(se) <- modelInfo$parameters_labels

  #### Result ####

  result <- list(VCOV = ACOV$VCOV,
                 se = se)

  return(result)

}

print_lpoly_message <- function(msg) {

  w <- nchar(msg)+4L

  cat("\n", "+", strrep("-", w), "+\n",
      "|  ", msg, "  |\n",
      "+", strrep("-", w), "+\n\n", sep = "")

  #### Result ####

  return(invisible(NULL))

}
