.ml_classification <- function(fit, classification, derivatives = TRUE) {
  if(!length(fit@Optim)) stop("Classification probabilities require a fitted measurement model.")
  classification <- match.arg(classification, c("modal", "prop"))
  if(derivatives) {
    result <- .get_lca_derivatives(fit, posterior_derivatives = TRUE)
    colnames(result$score) <- fit@modelInfo$parameters_labels
  } else {
    result <- list(posterior = .llca_posterior(fit))
  }
  result$weights <- .llca_weights(fit)
  transform <- .get_classification_error(result$posterior, result$weights,
                                         classification == "modal", result$dposterior)
  K <- ncol(result$posterior)
  dimnames(transform$D) <- list(paste0("Class", seq_len(K)), paste0("Assigned", seq_len(K)))
  if(derivatives) colnames(transform$dD) <- fit@modelInfo$parameters_labels
  c(result, transform)
}
