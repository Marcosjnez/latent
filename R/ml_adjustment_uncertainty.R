#### Free the classification logits at their fitted values ####

.ml_full_model <- function(fit) {
  info <- fit@modelInfo
  K <- fit@dataList$nclasses
  rows <- K + seq_len(K)[-1L]
  logits <- info$trans$states[rows, , drop = FALSE]
  info$param$states[rows, ] <- logits
  labels <- info$transparameters_labels
  labels <- labels[labels %in% c(info$parameters_labels, logits)]
  info$parameters_labels <- labels
  info$nparam <- length(labels)
  info$control_optimizer$transparam2param <- match(labels, info$transparameters_labels) - 1L
  info$control_manifold <- create_manifolds(
    list(list(manifold = "euclidean", parameters = names(info$param))), info$param)
  fit@modelInfo <- info
  fit@Optim$parameters <- fit@Optim$transparameters[labels]
  fit
}

#### Match participants when a measurement block comes from another fit ####

.ml_match_measurement_cases <- function(fit, source) {
  data <- fit@dataList$data
  old <- source@dataList$data
  i <- match(rownames(data), rownames(old))
  shared <- intersect(fit@dataList$variables, source@dataList$variables)
  weights <- function(object) {
    args <- object@dataList$args
    if(is.null(args$weights)) return(rep(1, nrow(object@dataList$data)))
    args$weights[match(rownames(object@dataList$data), rownames(args$data))]
  }
  if(nrow(data) != nrow(old) || anyNA(i) ||
     (!length(shared) && .row_names_info(data, 1L) < 0L) ||
     !all(vapply(shared, function(nm) {
       identical(as.character(data[[nm]]), as.character(old[[nm]][i]))
     }, logical(1L))) ||
     !all(weights(fit) == weights(source)[i])) {
    stop("ML-adjusted uncertainty for an imported measurement model requires ",
         "the same people, matching row names, shared data and frequency weights.")
  }
  i
}

.ml_measurement_step <- function(fit, classification = NULL) {
  if(!is.null(fit@modelInfo$ml_assignment)) {
    source <- .staged_parent(fit)
    influence <- .ml_adjustment_uncertainty(fit, source, return_influence = TRUE)
    return(list(influence = influence, index = seq_len(nrow(influence))))
  }
  full <- if(inherits(fit, "multistage")) unrestricted_model_multistage(fit) else fit
  input <- if(is.null(classification)) .get_lca_derivatives(full) else .ml_classification(full, classification)
  labels <- fit@modelInfo$parameters_labels
  all_labels <- full@modelInfo$parameters_labels
  fixed <- setdiff(all_labels, labels)
  colnames(input$score) <- all_labels
  H <- hessian(full)
  P <- invert_hessian_latent(fit, H[labels, labels, drop = FALSE], labels,
                             object_name = "measurement-stage Hessian")
  index <- fit@dataList$short2full
  pattern <- seq_len(fit@dataList$npatterns)
  u <- input$score[, labels, drop = FALSE]
  if(length(fixed)) {
    source <- .staged_parent(fit)
    cases <- if(is.null(source@modelInfo$ml_assignment)) source else .staged_parent(source)
    i <- .ml_match_measurement_cases(fit, cases)
    previous <- .ml_measurement_step(source)
    if(!all(fixed %in% colnames(previous$influence))) {
      stop("Could not match the fixed measurement parameters to the previous model.")
    }
    prior <- previous$influence[previous$index[i], fixed, drop = FALSE]
    u <- u[index, , drop = FALSE] - prior %*% H[fixed, labels, drop = FALSE]
    influence <- cbind(prior, u %*% P)[, all_labels, drop = FALSE]
    pattern <- index
    index <- seq_along(i)
  } else {
    influence <- u %*% P
  }
  list(influence = influence, index = index, pattern = pattern, input = input)
}

#### Joint influence of the measurement, assignment and structural steps ####

.ml_adjustment_uncertainty <- function(fit, parent, return_influence = FALSE) {
  assignment <- fit@modelInfo$ml_assignment
  weights <- assignment$weights
  person <- assignment$person
  K <- fit@dataList$nclasses
  pattern <- parent@dataList$short2full
  # Change in the measurement estimates and the classification probabilities
  # per additional observation of each measurement response pattern.
  step <- .ml_measurement_step(parent, assignment$classification)
  measurement <- step$influence
  classification <- step$input
  probabilities <- classification$empirical[step$pattern, , drop = FALSE] +
    measurement %*% t(classification$dD)

  # D[true, assigned] is represented in the structural graph by a softmax
  # down each column of states, with the first assigned state as reference.
  true <- rep(seq_len(K), each = K - 1L)
  assigned <- rep(seq_len(K)[-1L], times = K)
  cell <- true + (assigned - 1L) * K
  D <- classification$D
  logits <- sweep(probabilities[, cell, drop = FALSE], 2L, D[cell], "/") -
    sweep(probabilities[, true, drop = FALSE], 2L, D[true], "/")
  colnames(logits) <- as.vector(fit@modelInfo$trans$states[K + seq_len(K)[-1L], , drop = FALSE])

  full <- .ml_full_model(fit)
  labels <- fit@modelInfo$parameters_labels
  # The measurement and structural prevalence intercepts are distinct estimates.
  first <- colnames(measurement)
  shared <- first %in% full@modelInfo$transparameters_labels
  first[shared] <- paste0("measurement.", first[shared])
  colnames(measurement) <- first
  previous <- cbind(measurement, logits)

  # Each person contributes one structural score, including all of their
  # fractional assignments. Missing structural covariates leave this score zero.
  score <- matrix(0, length(weights), length(labels), dimnames = list(NULL, labels))
  C1 <- matrix(0, length(first), length(labels), dimnames = list(first, labels))
  if(length(labels)) {
    pattern_score <- .get_lca_derivatives(fit)$score
    proportional <- assignment$classification == "prop"
    for(s in seq_len(K)) {
      rows <- which(assignment$state == s)
      if(!length(rows)) next
      i <- person[rows]
      j <- pattern[i]
      u <- pattern_score[fit@dataList$short2full[rows], , drop = FALSE]
      if(proportional) {
        score[i, ] <- score[i, , drop = FALSE] + u * classification$posterior[j, s]
        # Negative derivative of the structural score through its row weights.
        dp <- matrix(classification$dposterior[j, s, , drop = FALSE], nrow = length(i))
        C1 <- C1 - crossprod(dp * weights[i], u)
      } else {
        score[i, ] <- u
      }
    }
  }

  # The same Hessian gives both the current curvature and the dependence
  # of the structural estimating equations on the classification logits.
  Hfull <- hessian(full)
  H <- Hfull[labels, labels, drop = FALSE]
  C <- rbind(C1, Hfull[colnames(logits), labels, drop = FALSE])
  P <- invert_hessian_latent(fit, H, labels, object_name = "structural-stage Hessian")
  prior <- previous[step$index, , drop = FALSE]
  effective <- score - prior %*% C
  if(return_influence) return(cbind(prior, effective %*% P))

  # The multinomial frequency covariance centers the influence columns.
  # Frequency weights count independent people, including in the meat.
  center <- function(x) {
    sweep(x, 2L, drop(crossprod(weights, x)) / sum(weights)) * sqrt(weights)
  }
  effective <- center(effective)
  B <- crossprod(effective)
  joint <- crossprod(cbind(center(prior), effective %*% P))
  list(H = H, B = B, C = C, joint_vcov = joint, full = full)
}
