compute_se_latscores <- function(fit) {
  if (!length(fit@parameters)) stop("The score object has not been fitted.")
  labels <- fit@modelInfo$parameters_labels
  values <- stats::setNames(rep(NA_real_, length(labels)), labels)
  covariances <- fit@Optim$weights
  offset <- 0L
  for (g in seq_along(covariances)) {
    n <- nrow(fit@parameters[[g]])
    m <- fit@dataList$models[[g]]
    q <- ncol(m$lambda)
    for (k in seq_along(covariances[[g]])) {
      B <- fit@Optim$weights[[g]][[k]]
      if (is.null(B)) next
      pattern <- fit@Optim$patterns[[g]][[k]]
      obs <- pattern$observed
      D <- crossprod(B, m$lambda[obs, , drop = FALSE]) - diag(q)
      E <- D %*% m$latent_cov %*% t(D) + crossprod(B, m$theta[obs, obs, drop = FALSE] %*% B)
      dimnames(E) <- list(colnames(m$lambda), colnames(m$lambda))
      E <- .latscores_covariance(E, fit@modelInfo$control_optimizer$tol, "prediction-error covariance")
      covariances[[g]][[k]] <- E
      errors <- sqrt(pmax(diag(E), 0))
      for (j in seq_len(q)) values[offset + (j-1L)*n + pattern$rows] <- errors[j]
    }
    offset <- offset + n*q
  }
  list(se = values, vcov = covariances, type = "prediction")
}

.latscores_uncertainty <- function(fit) {
  stored <- utils::getFromNamespace(".fit_uncertainty", "latent")(fit)
  if (length(stored)) stored else compute_se_latscores(fit)
}

.latscores_se_tables <- function(fit, values) {
  lapply(fit@modelInfo$param, function(block) {
    matrix(values[block], nrow(block), ncol(block), dimnames = dimnames(block))
  })
}
