# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 05/09/2026

#### Function to fit the model ####

fit_lmvnorm <- function(modelInfo) {

  control_optimizer <- modelInfo$control_optimizer
  control_optimizer$cores <-
    min(control_optimizer$rstarts,
        control_optimizer$cores)

  Optim <- optimizer(control_manifold = modelInfo$control_manifold,
                     control_transform = modelInfo$control_transform,
                     control_estimator = modelInfo$control_estimator,
                     control_optimizer = control_optimizer)

  names(Optim$parameters) <- modelInfo$parameters_labels
  names(Optim$transparameters) <- modelInfo$transparameters_labels

  if(!is.null(Optim$g)) names(Optim$g) <- modelInfo$parameters_labels
  if(!is.null(Optim$rg)) names(Optim$rg) <- modelInfo$parameters_labels
  if(!is.null(Optim$dir)) names(Optim$dir) <- modelInfo$parameters_labels

  #### Result ####

  return(Optim)

}

#### Function to compute standard errors ####

compute_se_lmvnorm <- function(dataList, modelInfo, Optim) {

  fit <- new("latent", call = match.call(), dataList = dataList,
              modelInfo = modelInfo, Optim = Optim)

  labels <- modelInfo$parameters_labels

  H <- get_hess(fit)$h
  H <- validate_covariance_matrix(
    H,
    labels = labels,
    object_name = "saturated-moment Hessian"
  )

  VCOV <- invert_information_matrix(
    H,
    labels = labels,
    object_name = "saturated-moment Hessian"
  )

  se <- standard_errors_from_vcov(
    VCOV,
    object_name = "saturated-moment variance-covariance matrix"
  )

  #### Result ####

  result <- list(
    H = H,
    VCOV = VCOV,
    se = se,
    type = "information"
  )

  return(result)

}

normalize_lmvnorm_se <- function(se) {

  if(isTRUE(se)) {

    result <- list(type = "information",
                   compute = TRUE)

  } else if(isFALSE(se)) {

    result <- list(type = "information",
                   compute = FALSE)

  } else if(is.character(se) &&
            length(se) == 1L && !is.na(se)) {

    se <- match.arg(tolower(se),
                    c("standard", "information", "robust"))

    if(se == "robust") {
      stop("Robust covariance estimation is not yet implemented in lmvnorm")
    }

    result <- list(type = "information",
                   compute = TRUE)

  } else {

    stop("se must be TRUE, FALSE, 'standard', or 'information'")

  }

  #### Result ####

  return(result)

}

#### Function to print progress messages ####

print_lmvnorm_message <- function(msg) {

  w <- nchar(msg)+4L

  cat("\n", "+", strrep("-", w), "+\n",
      "|  ", msg, "  |\n",
      "+", strrep("-", w), "+\n\n", sep = "")

  #### Result ####

  return(invisible(NULL))

}
