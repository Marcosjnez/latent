# The reported parameters can be transformations of the estimation coordinates.
# Later stages need the joint covariance in the original coordinates.
.store_uncertainty <- function(fit, result) {
  if(!length(result)) return(fit)

  covariance <- result$vcov
  if(is.null(covariance)) covariance <- result$VCOV
  if(is.null(covariance) || is.null(result$se)) {
    stop("The uncertainty calculation must return a covariance and standard errors.")
  }
  fit@uncertainty <- list(vcov = covariance, se = result$se,
                          H = result$H, B = result$B, C = result$C)
  inference <- result[intersect(c("type", "requested_type", "sample_se"), names(result))]
  if(!is.null(result$joint_vcov)) {
    inference$joint_vcov <- result$joint_vcov
  } else if(!is.null(result$free_VCOV) && !identical(result$free_VCOV, covariance)) {
    inference$free_vcov <- result$free_VCOV
  }
  fit@modelInfo$inference <- inference
  fit
}

.fit_with_uncertainty <- function(fit, ...) {
  .store_uncertainty(fit, se(fit, ..., .compact = TRUE))
}

.fit_uncertainty <- function(fit) {
  # Serialized fits from before the slot was introduced retain their SE list.
  value <- attr(fit, "uncertainty", exact = TRUE)
  if(!is.null(value)) return(value)
  old <- fit@Optim$SE
  if(!length(old)) return(list())
  covariance <- old$vcov
  if(is.null(covariance)) covariance <- old$VCOV
  list(vcov = covariance, se = old$se, H = old$H, B = old$B, C = old$C)
}

.fit_inference <- function(fit) {
  if(!is.null(fit@modelInfo$inference)) return(fit@modelInfo$inference)
  old <- fit@Optim$SE
  if(!length(old)) return(list())
  meta <- old[intersect(c("type", "requested_type", "sample_se", "joint_vcov"), names(old))]
  meta$free_vcov <- old$free_VCOV
  meta
}

.fit_native_vcov <- function(fit) {
  labels <- fit@modelInfo$parameters_labels
  meta <- .fit_inference(fit)
  if(!is.null(meta$free_vcov)) return(meta$free_vcov)
  V <- meta$joint_vcov
  if(is.null(V)) V <- .fit_uncertainty(fit)$vcov
  if(!is.matrix(V) || !all(labels %in% rownames(V))) return(NULL)
  if(identical(rownames(V), labels)) V else V[labels, labels, drop = FALSE]
}

.reported_uncertainty <- function(fit, parameters = NULL) {
  stored <- .fit_uncertainty(fit)
  if(is.null(parameters) && length(stored)) return(stored)
  if(!length(stored) && !is.null(fit@modelInfo$data_param$X_group) &&
     !inherits(fit, "multistep")) {
    stop("Rotation uncertainty requires a fitted source model. Supply fit to lrotate().")
  }
  labels <- unique(unlist(parameters, use.names = FALSE))
  if(!is.null(parameters) && length(stored) && all(labels %in% names(stored$se))) {
    stored$se <- stored$se[labels]
    stored$vcov <- stored$vcov[labels, labels, drop = FALSE]
    return(stored)
  }
  moment <- fit@modelInfo$moment_estimator
  if(is.null(moment) && is.null(attr(fit, "uncertainty", exact = TRUE))) {
    # Older moment fits identify the estimator only through the saved call.
    name <- tail(as.character(fit@call[[1L]]), 1L)
    if(name %in% c("lmean", "lpearson", "lyule", "lpoly", "lmvnorm")) moment <- name
  }
  if(is.null(parameters) && (inherits(fit, "lcfa") || !is.null(moment))) {
    parameters <- fit@modelInfo$parameters_labels
  }
  if(is.null(parameters) && !is.null(fit@modelInfo$data_param$X_group)) {
    parameters <- lefa_rotated_parameters(fit)
  }
  if(inherits(fit, "multistep")) {
    return(se(fit, parameters = parameters, .compact = TRUE))
  }
  meta <- .fit_inference(fit)
  robust <- identical(meta$requested_type, "robust") || identical(meta$type, "robust") ||
    identical(fit@dataList$VCOV_type, "robust") ||
    identical(fit@dataList$se_type, "robust")
  se(fit, type = if(robust) "robust" else "information", parameters = parameters, .compact = TRUE)
}
