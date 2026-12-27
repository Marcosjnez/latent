# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026

#### Function to create an lefa object ####

as_lefa <- function(fit, call) {

  fit@dataList$lefa_call <- call

  result <- new("lefa",
                version          = fit@version,
                call             = fit@call,
                timing           = fit@timing,
                dataList         = fit@dataList,
                modelInfo        = fit@modelInfo,
                Optim            = fit@Optim,
                parameters       = fit@parameters,
                transformed_pars = fit@transformed_pars,
                uncertainty      = .fit_uncertainty(fit),
                extra            = fit@extra)

  #### Result ####

  return(result)

}

#### Function to split CFA and rotation arguments ####

split_dots_lefa <- function(dots, projection, rotation) {

  rotation_names <- unique(unlist(lapply(rotation_names_lrotate(rotation),
                                         rotation_parameters_lrotate),
                                  use.names = FALSE))

  if(projection == "poblq") {
    rotation_names <- c(rotation_names, "constraints", "oblique")
  }

  # oblique is always a rotation argument, including an explicit NULL.
  # Never pass it to lcfa() when the fully oblique projection is retained.
  rotation_names <- unique(c(rotation_names, "oblique"))

  if(projection != "poblq" &&
     is.matrix(dots[["constraints"]])) {
    dots$constraints <- NULL
  }

  rotation_dots <- dots[intersect(names(dots), rotation_names)]

  cfa_names <- setdiff(names(dots),
                       c(rotation_names, "orthogonal"))

  cfa_dots <- dots[cfa_names]

  result <- list(
    cfa = cfa_dots,
    rotation = rotation_dots
  )

  #### Result ####

  return(result)

}

#### Function to create the exploratory factor model ####

create_lefa_model <- function(data, sample.cov, nfactors, model, group,
                              orth.lambda) {

  if(!is.null(model)) {

    #### Result ####

    return(model)

  }

  if(is.null(data)) {

    if(is.list(sample.cov)) {
      model_data <- sample.cov[[1L]]
    } else {
      model_data <- sample.cov
    }

  } else {

    model_data <- data

  }

  if(!is.null(group) && !is.null(data)) {

    if(is.null(colnames(model_data)) ||
       !(group %in% colnames(model_data))) {
      stop("The grouping variable is not present in data")
    }

    model_columns <- setdiff(colnames(model_data), group)

    if(length(model_columns) == 0L) {
      stop("No observed variables remain after removing the grouping variable")
    }

    model_data <- model_data[, model_columns, drop = FALSE]

  }

  if(orth.lambda) {

    model <- make_dense_lavaan(data = model_data,
                               nfactors = nfactors)

  } else {

    model <- make_lowerdiag_lavaan(data = model_data,
                                   nfactors = nfactors)

  }

  #### Result ####

  return(model)

}
