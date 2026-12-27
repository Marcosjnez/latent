# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

#### Function to create the dataList ####

create_lca_dataList <- function(data = NULL,
                                nclasses = NULL,
                                covariates = NULL,
                                outcomes = NULL,
                                gaussian = NULL,
                                multinomial = NULL,
                                model = NULL,
                                weights = NULL,
                                collapse = TRUE) {

  #### Out covariates, indicators, and outcomes names ####

  indicators_names <- intersect(c(multinomial, gaussian), colnames(data))
  covariates_names <- intersect(covariates, colnames(data))
  outcomes_names <- intersect(unlist(outcomes), colnames(data))
  variables <- c(indicators_names, covariates_names, outcomes_names)

  # Check for all missing variables:
  all_missing <- vapply(
    data[, variables, drop = FALSE],
    FUN = function(x) all(is.na(x)),
    FUN.VALUE = logical(1L)
  )
  if(any(all_missing)) {
    stop(
      "The following variable(s) have only missing values: ",
      paste(names(all_missing)[all_missing], collapse = ", ")
    )
  }

  #### Add each outcome to a likelihood model ####

  if(is.list(outcomes)) {
    if(is.null(names(outcomes)) || any(names(outcomes) == "")) {
      stop("All elements in outcomes must be named.")
    }
    # Check for unknown likelihoods:
    unknown <- setdiff(names(outcomes), c("gaussian", "multinomial"))
    if(length(unknown) > 0L) {
      stop(
        "Unknown outcome likelihood(s): ",
        paste(unknown, collapse = ", ")
      )
    }
  }

  # If outcomes is a character vector, transform it into a named likelihood list
  if(is.character(outcomes)) {

    out <- data[, outcomes, drop = FALSE]
    numeric_vars <- vapply(out, is.numeric, logical(1))
    outcomes <- list(
      gaussian = outcomes[numeric_vars],
      multinomial = outcomes[!numeric_vars]
    )

  }

  # Now outcomes is either NULL or a named list of likelihoods
  if(is.null(outcomes)) {
    outcomes$any_outcomes <- FALSE
    outcomes$outcomes_names <- NULL
  } else {
    outcomes$any_outcomes <- TRUE
    if(!is.null(outcomes$multinomial)) {
      multinomial <- c(multinomial, outcomes$multinomial)
      outcomes$outcomes_names <- c(outcomes$outcomes_names, outcomes$multinomial)
    }
    if(!is.null(outcomes$gaussian)) {
      gaussian <- c(gaussian, outcomes$gaussian)
      outcomes$outcomes_names <- c(outcomes$outcomes_names, outcomes$gaussian)
    }

    outcomes$outcomes_names <- intersect(outcomes$outcomes_names, colnames(data))

  }

  #### Create the design matrix from the covariates ####

  # Remove participants with missing data in any covariate:
  if(length(covariates_names) > 0L) {
    remove <- which(!complete.cases(data[, covariates_names, drop = FALSE]))
  } else {
    remove <- integer(0L)
  }

  if(length(remove) > 0L) {

    missing <- colSums(is.na(data[, covariates_names, drop = FALSE]))
    missing <- missing[missing > 0L]

    warning(
      "Missing data detected in covariates:\n",
      paste0(
        names(missing), ": ",
        missing,
        " missing observation",
        ifelse(missing == 1L, "", "s"),
        collapse = "\n"
      ),
      "\nIn total, ",
      length(remove),
      " observation",
      if(length(remove) == 1L) " was" else "s were",
      " removed."
    )

    data <- data[-remove, , drop = FALSE]

    if(!is.null(weights)) {
      weights <- weights[-remove]
    }

  }

  # Create the matrix of predictors for latent class probabilities:
  # covariates must be a character vector with the name of the predictors in data:
  design <- make_design_matrix(covariates = covariates_names, data = data)
  pdesign <- ncol(design) # Number of columns of the design matrix

  if(nrow(data) == 0L) {
    stop("No observations remain after removing rows with missing covariates.")
  }

  # Check for all missing variables again:
  all_missing <- vapply(
    data[, variables, drop = FALSE],
    FUN = function(x) all(is.na(x)),
    FUN.VALUE = logical(1L)
  )
  if(any(all_missing)) {
    stop(
      "The following variable(s) have only missing values after removing rows
      with missing covariates: ",
      paste(names(all_missing)[all_missing], collapse = ", ")
    )
  }

  # Number of subjects after removing rows with missingness in the covariates:
  nobs <- nrow(data)

  #### Find the unique data patterns and compute the weights ####

  any_continuous <- FALSE # If any variable is continuous, don't find patterns
  if(length(gaussian) > 0L) any_continuous <- TRUE
  patterns <- make_patterns(data = data[, variables, drop = FALSE],
                            weights = weights,
                            any_continuous = any_continuous || !collapse)

  design_patterns <- design[patterns$full2short, , drop = FALSE]

  #### Process the indicators ####

  # If at least two items are gaussian, check which of them are involved in
  # covariance structures in the model argument so they are modeled with a
  # multivariate normal distribution. Create also a target matrix where TRUE
  # means that a given covariance is estimated and FALSE means that it is fixed
  # to zero. The diagonal of target should be FALSE because variances are
  # not estimated directly but parameterized as exp(log variances):
  dependencies <- parse_lca_dependencies(model = model,
                                         gaussian = gaussian,
                                         multinomial = multinomial)

  gaussian_objects <- check_mvgaussian(gaussian, dependencies)
  # check_mvgaussian outputs gaussian, mvgaussian, and target:
  list2env(gaussian_objects, envir = environment())

  multinomial <- objects_multinomial_lca(data, patterns, multinomial, nclasses, model)
  gaussian <- objects_gaussian_lca(data, patterns, gaussian, nclasses)
  mvgaussian <- objects_mvgaussian_lca(data, patterns, mvgaussian, nclasses,
                                       target)

  list2env(multinomial, envir = environment())
  list2env(gaussian, envir = environment())
  list2env(mvgaussian, envir = environment())

  # Select the subset of data with the variables that are used in the
  # measurement model (keeping the original ordering):
  model_labels <- rep(c("multinomial", "gaussian", "mvgaussian"),
                      times = c(nmultinomial, ngaussian, nmvgaussian))
  model_vector <- c(multinomial_names, gaussian_names, mvgaussian_names)
  idx <- match(colnames(data), model_vector); idx <- idx[!is.na(idx)]
  # match each item with its respective likelihood model:
  variable_type <- model_labels[idx]
  names(variable_type) <- model_vector[idx]

  #### Possible response patterns and degrees of freedom ####

  # Get the number of possible response patterns:
  if(all(variable_type == "multinomial")) { # If all the items are multinomial...

    # If all the items are multinomial, the number of possible patterns is:
    npossible_patterns <- min(prod(multinomial_factor_lengths)-1L, nobs)
    # From technical manual of LatentGOLD 6.1 (p.68)

  } else { # If any item is not multinomial...

    npossible_patterns <- nobs

  }

  #### Check for residual dependencies in multinomial items ####

  mvmultinomial <- check_mvmultinomial(multinomial, dependencies, patterns)

  #### Store objects in dataList ####

  dataList <- vector("list")
  dataList$data <- data
  dataList$nclasses <- nclasses
  dataList$design <- design
  dataList$variable_type <- variable_type
  dataList$nobs <- nobs
  dataList$cov_patterns <- design_patterns
  dataList$npatterns <- patterns$npatterns
  dataList$npossible_patterns <- npossible_patterns
  dataList$pattern_names <- patterns$pattern_names
  dataList$pdesign <- pdesign
  dataList$pattern_weights <- patterns$pattern_weights
  dataList$full2short <- patterns$full2short
  dataList$short2full <- patterns$short2full
  dataList$gaussian <- gaussian
  dataList$mvgaussian <- mvgaussian
  dataList$multinomial <- multinomial
  dataList$mvmultinomial <- mvmultinomial
  dataList$dependencies <- dependencies
  dataList$indicators_names <- indicators_names
  dataList$covariates_names <- covariates_names
  dataList$outcomes_names <- outcomes_names
  dataList$variables <- variables
  dataList$outcomes <- outcomes
  dataList$class_names <- paste("Class", 1:nclasses, sep = "")

  #### Return ####

  return(dataList)

}
