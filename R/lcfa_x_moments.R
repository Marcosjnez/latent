# Joint within-pattern moments for continuous responses and fixed predictors.
.lcfa_x_moments <- function(data, items, predictors, sample.cov, sample.mean,
                            n, meanstructure, std.ov) {

  variables <- c(items, predictors)
  if(is.null(data)) {
    joint_cov <- validate_lcfa_sample_covariance(sample.cov, variables)
    sample.cov <- joint_cov[items, items, drop = FALSE]
    joint_mean <- sample.mean[variables]
    if(std.ov) {
      sd_y <- sqrt(diag(sample.cov))
      if(any(!is.finite(sd_y) | sd_y <= 0)) stop("Observed variances must be positive to standardize responses.")
      scale <- c(sd_y, rep(1, length(predictors)))
      joint_cov <- joint_cov / outer(scale, scale)
      joint_mean[items] <- 0
    }
    # sample.cov follows the usual R (n-1) denominator.
    patterns <- list(list(nobs = n, covariance = joint_cov*((n-1L)/n),
                          means = joint_mean))
    y_cov <- patterns[[1L]]$covariance[items, items, drop = FALSE]
  } else {
    joint <- data[, variables, drop = FALSE]
    n <- nrow(joint)
    patterns <- create_lmvnorm_patterns(joint)
    joint_mean <- colMeans(joint, na.rm = TRUE)
    if(length(patterns) == 1L) {
      y_cov <- patterns[[1L]]$covariance[items, items, drop = FALSE]
    } else {
      # Only used to initialize the CFA; the likelihood uses pattern moments.
      y_cov <- initial_lmvnorm_covariance(joint[, items, drop = FALSE]) * ((n-1L)/n)
    }
    sample.cov <- y_cov
    joint_cov <- NULL
  }

  x_patterns <- vector("list", length(patterns))
  for(j in seq_along(patterns)) {
    pat <- patterns[[j]]
    y <- intersect(items, names(pat$means))
    mean_x <- pat$means[predictors]
    if(!meanstructure) mean_x <- mean_x - joint_mean[predictors]
    x_patterns[[j]] <- list(mean_x = mean_x,
                            Sxx = pat$covariance[predictors, predictors, drop = FALSE],
                            Syx = pat$covariance[y, predictors, drop = FALSE])
    patterns[[j]] <- list(observed = items %in% y, observed_names = y,
                          nobs = pat$nobs, means = pat$means[y],
                          covariance = pat$covariance[y, y, drop = FALSE])
  }

  list(n = n, means = joint_mean[items], cov = y_cov, cov_input = sample.cov,
       mean_x = joint_mean[predictors], joint_mean = joint_mean, joint_cov = joint_cov,
       patterns = patterns, x_patterns = x_patterns)

}

# Normal-theory sampling covariance for least squares supplied with joint sample moments.
# Lavaan orders the intercept and slopes for each response before the lower
# triangle of the residual covariance. The two blocks are independent under
# conditional normality.
.lcfa_normal_dwls_x <- function(S, means, items, predictors) {

  Sxx <- S[predictors, predictors, drop = FALSE]
  Syx <- S[items, predictors, drop = FALSE]
  factor <- tryCatch(chol(Sxx), error = function(e) NULL)
  if(is.null(factor)) stop("The conditional predictor covariance must be positive definite.")
  precision <- chol2inv(factor)
  residual <- S[items, items, drop = FALSE] - tcrossprod(Syx %*% precision, Syx)
  if(any(diag(residual) <= 0)) stop("Conditional least squares requires positive residual response variances.")
  xbar <- means[predictors]
  # Invert E[(1,x)(1,x)'] using the centered predictor covariance.
  offset <- c(precision %*% xbar)
  design_inverse <- rbind(c(1 + sum(xbar*offset), -offset),
                          cbind(-offset, precision))
  reg <- kronecker(residual, design_inverse)
  cov <- asymptotic_normal(residual, cov = TRUE)
  as.matrix(Matrix::bdiag(reg, cov))

}
