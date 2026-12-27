# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

stored_sample_vcov_lcfa <- function(fit) {

  labels <- fit@modelInfo$parameters_labels
  VCOV <- .fit_uncertainty(fit)$vcov

  if(is.null(VCOV)) {
    VCOV <- matrix(0,
                   nrow = length(labels),
                   ncol = length(labels),
                   dimnames = list(labels, labels))
  }

  if(!is.matrix(VCOV)) {
    VCOV <- as.matrix(VCOV)
  }

  if(!is.null(rownames(VCOV)) &&
     !is.null(colnames(VCOV)) &&
     all(labels %in% rownames(VCOV)) &&
     all(labels %in% colnames(VCOV))) {
    VCOV <- VCOV[labels, labels, drop = FALSE]
  }

  rownames(VCOV) <- colnames(VCOV) <- labels

  #### Result ####

  return(VCOV)

}

normalize_lcfa_se <- function(se) {

  if(isTRUE(se)) {

    result <- list(sample = "standard", compute = TRUE)

  } else if(isFALSE(se)) {

    result <- list(sample = "standard", compute = FALSE)

  } else if(is.character(se) &&
            length(se) == 1L &&
            !is.na(se)) {

    se <- match.arg(tolower(se),
                    c("standard", "information", "robust"))

    result <- list(sample = if(se == "robust") "robust" else "standard",
                   compute = TRUE)

  } else {

    stop("se must be TRUE, FALSE, 'standard', 'information', or 'robust'")

  }

  #### Result ####

  return(result)

}

previous_models_lcfa <- function(dataList) {

  if(inherits(dataList$fit_moments, "latent")) {

    #### Result ####

    return(list(dataList$fit_moments))

  }

  models <- list()

  append_model <- function(object) {

    if(!inherits(object, "latent")) {
      return(invisible(NULL))
    }

    if(inherits(object, "multistep")) {
      models[[length(models)+1L]] <<- object
      return(invisible(NULL))
    }

    children <- object@extra[
      vapply(object@extra,
             FUN = \(x) inherits(x, "latent"),
             FUN.VALUE = logical(1L))
    ]

    if(length(children) > 0L) {
      for(child in children) append_model(child)
    } else {
      models[[length(models)+1L]] <<- object
    }

    return(invisible(NULL))

  }

  if(isTRUE(dataList$meanstructure) && dataList$cor == "pearson" &&
     !isTRUE(dataList$correlation_only)) {
    for(object in dataList$fit_means) append_model(object)
  }

  for(object in dataList$fit_cov) append_model(object)

  unique_models <- list()

  for(model in models) {

    duplicated <- length(unique_models) > 0L &&
      any(vapply(unique_models,
                 FUN = \(x) identical(x, model),
                 FUN.VALUE = logical(1L)))

    if(!duplicated) {
      unique_models[[length(unique_models)+1L]] <- model
    }

  }

  #### Result ####

  return(unique_models)

}
