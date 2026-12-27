# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

#### Structural after measurement methods ####

lca_bakk_kuha <- function(data,
                          nclasses = NULL,
                          gaussian = NULL,
                          multinomial = NULL,
                          covariates = NULL,
                          outcomes = NULL,
                          penalties = TRUE,
                          model = NULL,
                          weights = NULL,
                          start = NULL,
                          control = NULL,
                          do.fit = TRUE,
                          verbose = TRUE,
                          se = FALSE) {

  # This is the Bakk and Kuha method for estimating covariates:
  # https://bpspsychub.onlinelibrary.wiley.com/doi/10.1111/bmsp.12227

  #### Step 1: Measurement model ####

  fit1 <- lca(data = data,
              nclasses = nclasses,
              gaussian = gaussian,
              multinomial = multinomial,
              covariates = NULL,
              outcomes = NULL,
              penalties = penalties,
              model = model,
              weights = weights,
              start = start,
              adjustment = "none",
              control = control,
              do.fit = do.fit,
              verbose = verbose,
              se = se)

  #### Step 2: Fitting the structural part and fixing the measurement part ####

  fit2 <- lca(data = data,
              nclasses = nclasses,
              gaussian = gaussian,
              multinomial = multinomial,
              covariates = covariates,
              outcomes = outcomes,
              penalties = penalties,
              model = c(model, fit1),
              weights = weights,
              start = start,
              adjustment = "none",
              control = control,
              do.fit = do.fit,
              verbose = verbose,
              se = se)

  #### Result ####

  return(fit2)

}

lca_ml <- function(data,
                   nclasses = NULL,
                   gaussian = NULL,
                   multinomial = NULL,
                   covariates = NULL,
                   outcomes = NULL,
                   penalties = TRUE,
                   model = NULL,
                   weights = NULL,
                   start = NULL,
                   control = NULL,
                   do.fit = TRUE,
                   verbose = TRUE,
                   classification = "modal",
                   se = FALSE) {

  # This code runs the three-steps method of LatentGold with options:
  # Analysis: Covariates
  # Classification: Modal / Proportional
  # Adjustment: ML

  #### Step 1: Measurement model ####

  classification <- match.arg(classification, c("modal", "prop"))
  data <- as.data.frame(data)
  # A dependency belongs to the stage that observes both variables.
  blocks <- if(inherits(model, "llca")) list(model) else model
  pairs <- extract_cov_pairs(blocks)
  measurement_model <- blocks
  if(!is.null(pairs)) {
    items <- c(gaussian, multinomial)
    distal <- unlist(outcomes, use.names = FALSE)
    first <- pairs$lhs %in% items & pairs$rhs %in% items
    last <- pairs$lhs %in% distal & pairs$rhs %in% distal
    if(any(!first & !last)) {
      stop("Each ML-adjusted residual dependency must link two indicators or two distal outcomes.")
    }
    syntax <- vapply(blocks, function(block) {
      is.character(block) && any(grepl("~~", block, fixed = TRUE))
    }, logical(1L))
    statements <- paste(pairs$lhs, "~~", pairs$rhs)
    blocks <- blocks[!syntax]
    measurement_model <- c(blocks, as.list(statements[first]))
  }
  structural_model <- blocks[!vapply(blocks, inherits, logical(1L), what = "llca")]
  if(!is.null(pairs)) structural_model <- c(structural_model, as.list(statements[last]))
  if(!is.null(rownames(measurement_model$beta))) {
    intercept <- rownames(measurement_model$beta) == "(Intercept)"
    measurement_model$beta <- if(any(intercept)) measurement_model$beta[intercept, , drop = FALSE]
  }
  fit1 <- lca(data = data,
              nclasses = nclasses,
              gaussian = gaussian,
              multinomial = multinomial,
              covariates = NULL,
              outcomes = NULL,
              penalties = penalties,
              model = measurement_model,
              weights = weights,
              start = start,
              adjustment = "none",
              control = control,
              do.fit = do.fit,
              verbose = verbose)

  #### Step 2: Classification probabilities and assignments ####

  assignment <- .ml_classification(fit1, classification, derivatives = FALSE)
  class_error <- assignment$D
  if(any(!is.finite(class_error)) || any(colSums(class_error) == 0)) {
    stop("ML adjustment requires positive mass for each latent and assigned class.")
  }
  if(any(class_error == 0)) {
    stop("A classification-error probability is zero. Its reference logit is undefined.")
  }
  person <- seq_len(nrow(data))
  case_weights <- if(is.null(weights)) rep(1, length(person)) else weights
  pattern <- fit1@dataList$short2full
  if(classification == "modal") {
    state <- max.col(assignment$posterior, ties.method = "first")[pattern]
  } else {
    state <- rep(seq_len(nclasses), times = length(person))
    person <- rep(person, each = nclasses)
    weights <- case_weights[person] * assignment$posterior[cbind(pattern[person], state)]
    keep <- weights > 0
    person <- person[keep]
    state <- state[keep]
    weights <- weights[keep]
    data <- data[person, , drop = FALSE]
  }
  data$states <- factor(state, levels = seq_len(nclasses))

  # The states block has assigned classes in rows and latent classes in columns.
  log_class_error <- log(class_error) - log(class_error[, 1L])
  states_model <- rbind(t(class_error), t(log_class_error))
  rownames(states_model) <- c(
    paste0("prob(", seq_len(nclasses), ")"),
    paste0("logprob(", seq_len(nclasses), ")")
  )
  colnames(states_model) <- paste("Class", seq_len(nclasses), sep = "")
  structural_model$states <- states_model

  #### Step 3: Fitting the structural part using the states ####

  fit2 <- lca(data = data,
              nclasses = nclasses,
              multinomial = "states",
              covariates = covariates,
              outcomes = outcomes,
              model = structural_model,
              weights = weights,
              penalties = penalties,
              start = start,
              adjustment = "none",
              control = control,
              do.fit = do.fit,
              verbose = verbose)

  #### Multistage object ####

  result <- as_multistage_llca(fit = fit2,
                               previous_models = list(fit1))
  # Missing structural covariates can remove rows from the second fit.
  retained <- match(rownames(fit2@dataList$data), rownames(data))
  result@modelInfo$ml_assignment <- list(classification = classification,
                                         person = person[retained],
                                         state = state[retained],
                                         weights = case_weights)
  if(se && do.fit) result <- .fit_with_uncertainty(result)

  #### Result ####

  return(result)

}

#### Function to create a multistage llca object ####

as_multistage_llca <- function(fit, previous_models = list()) {

  if(!inherits(fit, "llca")) {
    stop("fit must inherit from class 'llca'.")
  }
  if(!is.list(previous_models)) {
    previous_models <- list(previous_models)
  }

  previous_models <- c(fit@extra, previous_models)
  previous_models <- previous_models[
    vapply(previous_models,
           FUN = \(x) inherits(x, "latent"),
           FUN.VALUE = logical(1L))
  ]
  if(!is.null(fit@dataList$lengths) ||
     any(vapply(previous_models, \(x) !is.null(x@dataList$lengths), logical(1L)))) {
    stop("Multistage fitting is not yet implemented for temporal models.")
  }

  result <- new("multistage_llca",
                version            = fit@version,
                call               = fit@call,
                timing             = fit@timing,
                dataList           = fit@dataList,
                modelInfo          = fit@modelInfo,
                Optim              = fit@Optim,
                parameters         = fit@parameters,
                transformed_pars   = fit@transformed_pars,
                extra              = previous_models)

  #### Result ####

  return(result)

}

#### Function to recursively collect previous llca models ####

expand_llca_models <- function(models) {

  if(!is.list(models)) {
    models <- list(models)
  }

  result <- list()

  add_model <- function(model) {

    if(!inherits(model, "llca")) {

      #### Result ####

      return(invisible(NULL))

    }

    if(!is.null(model@dataList$lengths)) {
      stop("Multistage fitting is not yet implemented for temporal models.")
    }

    previous <- model@extra
    previous <- previous[
      vapply(previous,
             FUN = \(x) inherits(x, "llca"),
             FUN.VALUE = logical(1L))
    ]

    for(previous_model in previous) {
      add_model(previous_model)
    }

    duplicated <- length(result) > 0L &&
      any(vapply(result,
                 FUN = \(x) identical(x, model),
                 FUN.VALUE = logical(1L)))

    if(!duplicated) {
      result[[length(result)+1L]] <<- model
    }

    #### Result ####

    return(invisible(NULL))

  }

  for(model in models) {
    add_model(model)
  }

  #### Result ####

  return(result)

}
